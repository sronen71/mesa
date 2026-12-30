"""Two-rate finite-volume replay on actual, fixed-mass stellar trajectories.

The short-step run supplies nuclear production and the motion of zone faces.
Work with differences from the fine trajectory to avoid subtracting a large
mixing term from a small source. This is a necessary consistency check before
building a global multirate Newton solver. It cannot demonstrate a speedup.
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded
from report import write, project
from compare import profile, table
from packets import load


def states(folder, net, all_times=True):
    meta = json.loads((folder / "run.json").read_text())
    data = json.loads((folder / "result.json").read_text())
    if meta["mesh"] != "fixed" or data["termination"] != "max_age" or meta["net"] != net.n:
        raise ValueError("Need complete fixed-grid restarts")
    # These experiments use the same target across the two suites. Read it
    # from the actual inlists instead of selecting one for a particular star.
    cols = [
        float(v.lower().replace("d", "e"))
        for f in folder.glob("inlist*")
        if f.is_file()
        for v in re.findall(r"(?im)^\s*varcontrol_target\s*=\s*([^, !\n]+)", f.read_text())
    ]
    if len(set(cols)) != 1 or cols[0] <= 0:
        raise ValueError("Expected an unambiguous positive varcontrol_target")
    meta["tolerance"] = cols[0]
    hist = table(folder / "LOGS/history.data")
    models = hist["model_number"]
    keys = "dm logT logP logRho pressure entropy ye v_div_cs radius_cm lum_erg_s eps_nuc non_nuc_neu dwork_dm log_sig_mix energy total_energy dE mixing_type mass".split()
    frames = []
    for j in range(0 if all_times else len(models) - 1, len(models)):
        p = profile(folder, models[j])
        f = {k: p[k] for k in keys if k in p}
        f["x"] = np.stack([p[iso] for iso in net.labels], axis=1)
        f["dt"] = hist["time_step_sec"][j]
        f["sig"] = np.where(p["log_sig_mix"][:-1] > -99, 10 ** p["log_sig_mix"][:-1], 0)
        f["work"] = np.cumsum(f["dm"] * f["dwork_dm"], dtype=np.longdouble).astype(float)
        dm = f["dm"]
        f["pf"] = (dm[:-1] * f["pressure"][1:] + dm[1:] * f["pressure"][:-1]) / (dm[:-1] + dm[1:])
        if frames:
            np.testing.assert_allclose(f["dm"], frames[0]["dm"], rtol=2e-12)
        frames.append(f)
    return meta, data, frames


def divergence(flux):
    """Inward minus outward transfer, with zero flux at both domain edges."""
    out = np.zeros((len(flux) + 1, *flux.shape[1:]))
    out[1:] += flux
    out[:-1] -= flux
    return out


def solve(dm, interior, edge, rhs):
    """Implicit finite-volume diffusion. interior and edge are in grams."""
    tri = np.zeros((3, len(dm)))
    tri[0, 1:] = -interior
    tri[2, :-1] = -interior
    tri[1] = dm
    tri[1, :-1] += interior + edge
    tri[1, 1:] += interior + edge
    return solve_banded((1, 1), tri, rhs)


def prediction(prev, now, t, key):
    return now[key] + (t / now["dt"]) * (now[key] - prev[key])


def partition(hist, h, split, tol, lock):
    a, b, c = hist
    fast = np.zeros(len(b["dm"]), bool)
    for key in ["logT", "logP", "logRho", "ye", "entropy", "x"]:
        # Difference of two backward slopes estimates the local curvature.
        error = np.abs((c[key] - b[key]) / c["dt"] - (b[key] - a[key]) / b["dt"]) * h**2 / (c["dt"] + b["dt"])
        if key.startswith("log"):
            error *= np.log(10.0)
        if key == "entropy":
            error /= np.maximum(abs(c[key]), 1)
        if key == "x":
            error = np.max(error, axis=1)
        fast |= error > tol
    for f in hist:
        fast |= (
            (f["logT"] >= np.log10(split))
            | (abs(f["v_div_cs"]) >= 1)
            | (c["mixing_type"] != f["mixing_type"])
        )
    if lock == "radiative":
        # Only subcycle between regions that have stayed radiative over
        # the entire predictor history, including one stencil of margin.
        for f in hist:
            fast[:-1] |= f["sig"] > 0
            fast[1:] |= f["sig"] > 0
    if lock == "flux":
        # Bound the energy displaced during a coarse step by extrapolating
        # the last change of each flux. Test both adjacent mass elements.
        for key in ["lum_erg_s", "work"]:
            change = abs(c[key] - b[key]) * h * h / c["dt"]
            budget = tol * c["dm"] * c["energy"]
            fast |= (change + np.r_[0.0, change[:-1]]) > budget
    # Include a neighbor on each side for the stellar equation stencil.
    fast[:-1] |= fast[1:].copy()
    fast[1:] |= fast[:-1].copy()
    if lock in ("flux", "connected"):
        # Never cut a connected region of nonzero measured diffusion.
        active = np.logical_or.reduce([p["sig"] > 0 for p in hist])
        groups = np.cumsum(np.r_[False, ~active])
        fast = np.bincount(groups, weights=fast)[groups] > 0
    return fast


def joined(a, b, quiet):
    """A new convective region overlaps two previously distinct ones.

    Only consider mergers that touch a slow zone. This includes very short
    lived contacts. It cannot on its own identify an O/Si shell merger.
    """
    old = a["mixing_type"] == 1
    new = b["mixing_type"] == 1
    edges = np.flatnonzero(np.diff(np.r_[False, new, False]))
    for left, right in edges.reshape(-1, 2):
        if quiet[left:right].any():
            runs = np.count_nonzero(np.diff(np.r_[False, old[left:right], False]))
            if runs >= 4:
                return True
    return False


def replay(hist, future, split, tol, lock, net):
    prev, base = hist[-2:]
    dm = base["dm"]
    last = future[-1]
    h = sum(f["dt"] for f in future)
    fast = partition(hist, h, split, tol, lock)
    quiet = ~fast
    cross = fast[:-1] != fast[1:]
    within = fast[:-1] & fast[1:]
    outer = quiet[:-1] & quiet[1:]
    dx = np.zeros_like(base["x"])
    reg = np.zeros_like(dx[:-1])
    dflux = np.zeros_like(reg)
    energy = np.zeros_like(dm)
    transported = energy[:-1].copy()
    work = energy[:-1].copy()
    luminosity = energy[:-1].copy()
    physical = energy.copy()
    t = 0.0
    start = base
    edge_error = 0.0
    shock = False
    mixed = False
    bridge = False
    exchange = np.zeros_like(base["sig"])
    switched = np.zeros_like(cross)
    contact = False
    pressure_valid = True
    prediction_min = 0.0
    for f in future:
        dt = f["dt"]
        t += dt
        # Supply the fine reaction increments. Solve the fast block with
        # predicted boundary values instead of the correct fine neighbors.
        xpred = prediction(prev, base, t, "x")
        # Shorten the extrapolation coherently across species if a trace
        # abundance would be depleted. The sum is preserved.
        change = xpred - base["x"]
        limit = np.divide(np.maximum(base["x"], 0.0), -change, out=np.ones_like(xpred), where=change < 0)
        xpred = base["x"] + np.minimum(1.0, limit.min(axis=1))[:, None] * change
        pred = xpred - f["x"]
        if np.any(cross):
            adjacent = np.r_[False, cross] | np.r_[cross, False]
            prediction_min = min(prediction_min, xpred[adjacent & quiet].min())
        g = f["sig"] * dt
        inter = g * cross
        rhs = dm[:, None] * dx
        rhs[:-1] += inter[:, None] * pred[1:] * fast[:-1, None]
        rhs[1:] += inter[:, None] * pred[:-1] * fast[1:, None]
        dx = solve(dm, g * within, inter, rhs)
        delta = np.where(fast[:, None], dx, pred)
        reg += inter[:, None] * (delta[:-1] - delta[1:])
        dflux += g[:, None] * (f["x"][:-1] - f["x"][1:])
        # Predict pressure and luminosity from the previous accepted states.
        # Condition pressure work on the measured effective area times speed.
        p = prediction(prev, base, t, "pf")
        pressure_valid &= bool(np.all(p[cross] > 0))
        edge_error = max(edge_error, abs(p / f["pf"] - 1)[cross].max(initial=0.0))
        fw = dt * f["work"][:-1]
        work += fw * (p / f["pf"] - 1)
        lum = dt * f["lum_erg_s"][:-1]
        luminosity += dt * prediction(prev, base, t, "lum_erg_s")[:-1] - lum
        transported += fw * (last["pf"] / f["pf"] - 1) + dt * last["lum_erg_s"][:-1] - lum
        # Include the composition-dependent change in internal energy
        # before the structure solve and time-centered thermal neutrino loss.
        split_energy = f["energy"] - f["dE"] - start["energy"]
        heat = dt * (f["eps_nuc"] - 0.5 * (start["non_nuc_neu"] + f["non_nuc_neu"]))
        energy += heat
        physical += split_energy + heat - dt * (f["dwork_dm"] + np.diff(f["lum_erg_s"], prepend=0) / dm)
        shock |= bool(np.any(quiet & ((abs(f["v_div_cs"]) >= 1) | (f["logT"] >= np.log10(split)))))
        switched |= cross & ((g > 0) != (base["sig"] > 0))
        bridge |= bool(switched.any())
        # Integrated mass-fraction flow in units of the smaller neighbor.
        # Count each direction without canceling flow reversals.
        exchange[cross] += g[cross] * abs(f["x"][:-1][cross] - f["x"][1:][cross]).sum(axis=1)
        contact |= joined(start, f, quiet)
        mixed |= bool(np.any(cross & (g > 0)))
        start = f
    # Close the quiet side once, using exactly the same integrated flux
    # through every interface. The fine side already includes its share.
    g = last["sig"] * h * outer
    correction = g[:, None] * (last["x"][:-1] - last["x"][1:]) - outer[:, None] * dflux
    load = divergence(correction + reg)
    load[fast] = 0
    dx[quiet] = solve(dm, g, np.zeros_like(g), load)[quiet]
    source = h * (last["eps_nuc"] - 0.5 * (base["non_nuc_neu"] + last["non_nuc_neu"])) - energy
    source[fast] = 0
    de = source + divergence(np.where(cross, work + luminosity, outer * transported)) / dm
    # Account for the outer boundary if it participates in the coarse step.
    if quiet[-1]:
        surface = sum(f["dt"] * (f["lum_erg_s"][-1] + f["work"][-1]) for f in future)
        surface -= h * (last["lum_erg_s"][-1] + last["work"][-1])
        de[-1] += surface / dm[-1]
    else:
        surface = 0.0
    de0 = physical - (last["total_energy"] - base["total_energy"])
    balance = abs(dm @ (de - source) - surface) / np.sum(dm * last["energy"])
    # Compare the implied pressure-work and energy source at the seam
    # to a fractional local thermal-energy budget.
    energy_scale = max(abs(de / last["energy"]))
    return dict(
        quiet=quiet.mean(),
        bridge=bridge,
        contact=contact,
        switched_exchange=(exchange / np.minimum(dm[:-1], dm[1:]))[switched].max(initial=0.0),
        pressure_valid=pressure_valid,
        min_predicted_X=prediction_min,
        interfaces=int(cross.sum()),
        diffusive=mixed,
        new_fast=shock,
        abs_X=abs(dx).max(),
        abs_ye=abs(dx @ net.protons).max(),
        min_X=(last["x"] + dx).min(),
        max_sum=abs(dx.sum(axis=1)).max(),
        mass_residual=abs(dm @ dx).max() / dm.sum(),
        max_pressure_prediction=edge_error,
        energy_error=energy_scale,
        max_native_energy_residual=max(abs(de0 / last["energy"])),
        energy_residual=balance,
        exchange_X_g=abs(reg).sum(),
        work_error_erg=abs(work[cross]).sum(),
        lum_error_erg=abs(luminosity[cross]).sum(),
    )


def screen(f, net, tol):
    floor = -128 * net.n * np.finfo(float).eps
    return bool(
        not (f["new_fast"] or f["bridge"] or f["contact"])
        and f["pressure_valid"]
        and f["max_pressure_prediction"] <= tol
        and f["energy_error"] <= tol
        and f["abs_X"] <= tol
        and f["abs_ye"] <= tol
        and f["min_predicted_X"] >= floor
        and f["min_X"] >= floor
        and f["max_sum"] <= 1e-9
        and f["mass_residual"] <= 1e-12
        and f["energy_residual"] <= 1e-12
    )


def check(net, base, coarser):
    meta, data, seq = states(base, net)
    m, d, cmp = states(coarser, net, False)
    if meta["model_sha256"] != m["model_sha256"] or not np.isclose(
        data["stellar_seconds"], d["stellar_seconds"], rtol=1e-12
    ):
        raise ValueError("Not the same interval")
    a, b = seq[-1], cmp[-1]
    np.testing.assert_allclose(a["dm"], b["dm"], rtol=2e-12)
    bounds = dict(
        abs_X=abs(a["x"] - b["x"]).max(),
        abs_ye=abs(a["ye"] - b["ye"]).max(),
        energy_error=abs((a["total_energy"] - b["total_energy"]) / a["energy"]).max(),
    )
    rows = []
    for lock in ["free", "connected", "flux", "radiative"]:
        for ratio in [2, 4]:
            for end in range(len(seq), ratio + 2, -ratio):
                i = end - ratio
                f = replay(seq[i - 3 : i], seq[i:end], meta["split"], meta["tolerance"], lock, net)
                passed = screen(f, net, meta["tolerance"]) and all(f[k] <= v for k, v in bounds.items())
                phase = "silicon" if meta["case"] == "silicon" else "iron"
                ceiling = project(
                    net.n, phase, 1 - (1 - data["burn"] / data["step_wall"]) * f["quiet"] * (1 - 1 / ratio)
                )
                rows.append(
                    dict(
                        case=meta["case"],
                        net=net.n,
                        group_diffusion=lock,
                        ratio=ratio,
                        end=end,
                        dt=sum(s["dt"] for s in seq[i:end]),
                        **f,
                        **{"reference_" + k: v for k, v in bounds.items()},
                        passes_screen=passed,
                        ideal_gain_at_fine_cadence_pct=ceiling["change_pct"],
                    )
                )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--sample", nargs=3, action="append", required=True, metavar=("DESC", "FINE", "DOUBLE_STEP")
    )
    args = p.parse_args()
    rows = []
    for desc, fine, coarse in args.sample:
        network = load(desc)
        result = check(network, Path(fine), Path(coarse))
        print(fine, len(result), sum(r["passes_screen"] for r in result), flush=True)
        rows += result
        write(args.output, rows)
