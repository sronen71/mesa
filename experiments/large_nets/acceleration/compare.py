"""Inspect MESA restarts. Compare only a common duration or a verified event."""

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np


def table(path):
    with path.open() as f:
        for _ in range(5):
            next(f)
        names = next(f).split()
        a = np.loadtxt(f, ndmin=2)
    if a.size == 0 or a.shape[1] != len(names) or not np.isfinite(a).all():
        raise ValueError(f"Invalid data in {path}")
    return dict(zip(names, a.T, strict=True))


def accepted_weights(log, history):
    """Pair each accepted step with its derivative weights, ignoring stale trials."""
    traced = "BDF_ORDER" in log
    cap = False
    trial = None
    weights = []
    for line in log.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if tokens[0] == "BDF_ORDER":
            trial = (int(tokens[1]), int(tokens[2]), float(tokens[3]), float(tokens[4]))
        elif tokens[0] == "ERROR_CAP":
            cap = True
        elif tokens[0] == "ATTEMPT":
            if int(tokens[2]) in (0, 3):
                model = int(tokens[1])
                if traced and (trial is None or trial[0] != model):
                    raise ValueError("Missing time-method record")
                _, order, a, b = trial or (model, 1, 1.0, 0.0)
                i = len(weights)
                if i >= len(history["model_number"]) or history["model_number"][i] != model:
                    raise ValueError("Time-method records disagree with history")
                if order == 2 and i:
                    r = history["time_step_sec"][i] / history["time_step_sec"][i - 1]
                    expected = ((1 + 2 * r) / (1 + r), r * r / (1 + r))
                elif order == 1:
                    expected = (1, 0)
                else:
                    raise ValueError("Inconsistent order at startup")
                if not np.allclose((a, b), expected, rtol=1e-12, atol=0):
                    raise ValueError("Time-method weights disagree with step lengths")
                weights.append((a, b, cap))
            cap = False
            trial = None
    if len(weights) != len(history["model_number"]):
        raise ValueError("Incomplete time-method history")
    return weights


def inspect_run(folder, *, allow_min_timestep=False):
    history = table(folder / "LOGS/history.data")
    dt = history["time_step_sec"]
    if min(dt) <= 0 or not np.all(np.diff(history["model_number"]) == 1):
        raise ValueError(f"Missing or repeated step in {folder}")
    log = (folder / "log").read_text()
    timing = re.search(r"^wall (\S+) user (\S+) sys (\S+) RSS (\d+)", log, re.M)
    code = re.search(r"^termination code:\s*(\S+)", log, re.M)
    if not timing or not code:
        raise ValueError(f"Incomplete run in {folder}")
    wall, user, system, rss = map(float, timing.groups())
    timers = {k: float(v) for k, v in re.findall(r"^\s*(total|matrix|burn|net|solve) +([\d.]+) +", log, re.M)}
    attempts = [line.split(maxsplit=8) for line in log.splitlines() if line.startswith("ATTEMPT ")]
    completed = [a for a in attempts if int(a[2]) in (0, 3)]
    if [int(a[1]) for a in completed] != list(history["model_number"]):
        raise ValueError(f"Trace and accepted history disagree in {folder}")
    clocks = [line.split() for line in log.splitlines() if line.startswith("STEP_CLOCK ")]
    if clocks:
        # A failed final step also has a wall clock, but no accepted state.
        # Keep it separate. Only infall diagnostics may use a failed prefix.
        if allow_min_timestep and code[1] == "min_timestep_limit" and len(clocks) == len(dt) + 1:
            terminal = int(history["model_number"][-1]) + 1
            failed = [a for a in attempts if int(a[1]) == terminal]
            if (int(clocks[-1][1]) != terminal or not failed or
                    any(int(a[2]) not in (1, 2) for a in failed)):
                raise ValueError(f"Invalid incomplete timestep in {folder}")
            last = np.asarray(clocks.pop()[2:], dtype=float)
            if last.shape != (5,) or not np.isfinite(last).all() or last[0] <= 0:
                raise ValueError(f"Invalid failed-step clock in {folder}")
            timers["failed_step_wall"] = float(last[0])
            timers["failed_step_burn"] = float(last[1])
        if [int(row[1]) for row in clocks] != list(history["model_number"]):
            raise ValueError(f"Step clocks and accepted history disagree in {folder}")
        clocks = np.array([row[2:] for row in clocks], dtype=float)
        if clocks.shape != (len(dt), 5) or not np.isfinite(clocks).all() or np.any(clocks[:, 0] <= 0):
            raise ValueError(f"Invalid step times in {folder}")
        timers["step_wall"] = math.fsum(clocks[:, 0])
        timers["step_times"] = [
            dict(model=int(attempt[1]), dt=float(h), limit=attempt[8] if len(attempt) > 8 else "",
                 wall=float(row[0]), burn=float(row[1]), matrix=float(row[2]), net=float(row[3]), solve=float(row[4]))
            for attempt, h, row in zip(completed, dt, clocks, strict=True)
        ]
    weights = accepted_weights(log, history)
    # Each final attempt reports user+system CPU since that step began,
    # including the failed attempts. Adding intermediate reports double counts.
    return dict(
        run=str(folder),
        termination=code[1],
        stellar_seconds=math.fsum(dt),
        accepted=len(dt),
        bdf2_steps=sum(b > 0 for _, b, _ in weights),
        local_error_caps=sum(cap for _, _, cap in weights),
        redos=sum(a[2] == "1" for a in attempts),
        retries=sum(a[2] == "2" for a in attempts),
        iterations=int(re.search(r"total_num_solver_iterations +(\d+)", log)[1]),
        zones=[int(history["num_zones"].min()), int(history["num_zones"].max())],
        burn_max=int(history["burn_solver_maxsteps"].max()),
        rel_E_max=float(max(abs(history["rel_E_err"]))),
        rel_run_E=float(history["rel_run_E_err"][-1]),
        fe_core_infall=float(history["fe_core_infall"][-1]),
        center_ye=float(history["center_ye"][-1]),
        center_si28=float(history["center_si28"][-1]),
        center_entropy=float(history["center_entropy"][-1]),
        **{k: float(history[k][-1]) for k in ("fe_core_mass", "compactness_parameter") if k in history},
        log_center_T=float(history["log_center_T"][-1]),
        log_center_Rho=float(history["log_center_Rho"][-1]),
        wall=wall,
        cpu=user + system,
        step_cpu=sum(float(a[7]) for a in completed),
        rss_kib=int(rss),
        fallbacks=log.count("block_schur falling back"),
        **timers,
    )


def profile(folder, model):
    index = np.loadtxt(folder / "LOGS/profiles.index", skiprows=1, ndmin=2, dtype=int)
    number = index[index[:, 0] == model, 2][-1]
    d = table(folder / f"LOGS/profile{number}.data")
    d = {name: a[::-1] for name, a in d.items()}
    if np.any(np.diff(d["mass"]) <= 0) or min(d["dm"]) <= 0:
        raise ValueError(f"Invalid mass coordinate in {folder}")
    return d


def shell(d):
    # Location of the strongest positive nuclear source and its contiguous
    # half-maximum width. This is not an identification of a shell merger.
    mass = np.r_[0.0, d["mass"]]
    eps = d["eps_nuc"]
    k = eps.argmax()
    if eps[k] <= 0:
        return None
    lo = hi = k
    while lo > 0 and eps[lo - 1] >= eps[k] / 2:
        lo -= 1
    while hi + 1 < len(eps) and eps[hi + 1] >= eps[k] / 2:
        hi += 1
    return float((mass[k] + mass[k + 1]) / 2), float(mass[hi + 1] - mass[lo])


def difference(a, b):
    def isotopes(d):
        keys = list(d)
        return [name for name in keys[keys.index("burn_num_iters") + 1 : keys.index("zbar_div_abar")]
                if name != "velocity"]

    species = isotopes(a)
    if not species or species != isotopes(b):
        raise ValueError("Networks differ")
    # MESA 'mass' is the outer face. Interpolate at union cell centers for
    # pointwise tests. Integrate cell averages exactly over their overlaps.
    ma, mb = a["mass"], b["mass"]
    common = min(ma[-1], mb[-1])
    edges = np.union1d(np.r_[0.0, ma], mb)
    edges = edges[edges <= common]
    w = np.diff(edges)
    ia, ib = (np.searchsorted(m, edges[1:]) for m in (ma, mb))
    ca, cb = (0.5 * (np.r_[0.0, m[:-1]] + m) for m in (ma, mb))
    centers = np.union1d(ca, cb)
    centers = centers[centers <= common]

    def peak(key, limit=common):
        if np.array_equal(ma, mb):
            return float(max(abs(a[key][ca <= limit] - b[key][ca <= limit])))
        x = centers[centers <= limit]
        return float(max(abs(np.interp(x, ca, a[key]) - np.interp(x, cb, b[key]))))

    def integral(key):
        return float(w @ abs(a[key][ia] - b[key][ib]))

    def rel_l1(key):
        denom = float(w @ abs(a[key][ia]))
        return integral(key) / denom if denom > 0 else None

    xmax, name = max((peak(key), key) for key in species)
    cxmax, core_name = max((peak(key, 2.5), key) for key in species)
    mismatch = a["mixing_type"][ia] != b["mixing_type"][ib]
    core_w = np.diff(np.minimum(edges, 2.5))
    return dict(
        abs_X=xmax,
        isotope=name,
        core_abs_X=cxmax,
        core_isotope=core_name,
        isotope_mass_l1_msun=max(map(integral, species)),
        mixing_mismatch_msun=float(w[mismatch].sum()),
        core_mixing_mismatch_msun=float(core_w[mismatch].sum()),
        abs_ye=peak("ye"),
        abs_entropy=peak("entropy"),
        core_abs_entropy=peak("entropy", 2.5),
        core_abs_ye=peak("ye", 2.5),
        abs_logT=peak("logT"),
        abs_logRho=peak("logRho"),
        abs_logP=peak("logP"),
        luminosity_rel_l1=rel_l1("luminosity"),
        heating_rel_l1=rel_l1("eps_nuc"),
        thermal_neutrino_rel_l1=rel_l1("non_nuc_neu"),
        nuclear_neutrino_rel_l1=rel_l1("eps_nuc_neu_total")
        if "eps_nuc_neu_total" in a and "eps_nuc_neu_total" in b
        else None,
        peak_mach=[float(max(abs(d["v_div_cs"]))) for d in (a, b) if "v_div_cs" in d],
        peak_width_msun=[shell(a), shell(b)],
        mass_gap_msun=float(abs(ma[-1] - mb[-1])),
    )


def fixed_energy(left, right):
    """Sum the sources reported at each accepted step on a common fixed mesh.

    The coupled profile contains endpoint rates. Split zones instead report
    the average nuclear heating used by MESA. BDF2 steps use their actual
    variable-step quadrature weights. First-order thermal neutrino estimates
    use endpoint rates, whereas MESA time-centers them in its energy balance.
    """
    quantities = ("eps_nuc", "eps_nuc_neu_total", "non_nuc_neu")
    totals = []
    mass = None
    for folder in (left, right):
        h = table(folder / "LOGS/history.data")
        weights = accepted_weights((folder / "log").read_text(), h)
        total = 0
        increment = 0
        for model, dt, (a, b, _) in zip(h["model_number"], h["time_step_sec"], weights, strict=True):
            d = profile(folder, model)
            if mass is None:
                mass = d["mass"]
            if d["mass"].shape != mass.shape or not np.allclose(d["mass"], mass, rtol=1e-12, atol=0):
                raise ValueError("Integrated sources require the same fixed mesh at every step")
            increment = (dt * d["dm"] * np.stack([d[key] for key in quantities]) + b * increment) / a
            total = total + increment
        totals.append(total)
    result = {}
    for key, a, b in zip(quantities, *totals, strict=True):
        norm = math.fsum(abs(a))
        result[key] = dict(
            reference_erg=math.fsum(a),
            trial_erg=math.fsum(b),
            profile_rel_l1=math.fsum(abs(a - b)) / norm if norm else None,
        )
    return result


def compare(left, right, event=False, energy=False):
    if all((d / "run.json").exists() for d in (left, right)):
        meta = [json.loads((d / "run.json").read_text()) for d in (left, right)]
        for run in meta:
            run.setdefault("effective_net", run.get("requested_net"))
        if any(
            meta[0].get(k) != meta[1].get(k)
            for k in ("case", "model_sha256", "net", "effective_net", "initial_model", "mlt", "snapshot", "boundary")
        ):
            raise ValueError("Different starting models, networks, boundaries or convection settings")
    runs = [inspect_run(f) for f in (left, right)]
    histories = [table(f / "LOGS/history.data") for f in (left, right)]
    a, b = runs
    if event:
        goals = []
        for folder, run in zip((left, right), runs, strict=True):
            config = (folder / "inlist_big_net").read_text()

            def param(key):
                token = re.findall(rf"^\s*{key}\s*=\s*([^,!\s]+)", config, re.M)[-1]
                return float(token.lower().replace("d", "e"))

            goal = param(r"xa_central_lower_limit\(1\)")
            goals.append((goal, param("when_to_stop_rtol"), param("when_to_stop_atol")))
            x = run["center_si28"]
            if (
                run["termination"] != "xa_central_lower_limit"
                or not 0 <= goal - x <= goals[-1][1] * goal + goals[-1][2]
            ):
                raise ValueError("Missed the silicon endpoint")
        if goals[0] != goals[1]:
            raise ValueError("Different stopping conditions")
    elif not math.isclose(a["stellar_seconds"], b["stellar_seconds"], rel_tol=1e-12):
        raise ValueError(f"Different stellar durations in {left} and {right}")
    # Compare every matched accepted step as well as the final profiles.
    times = [np.cumsum(h["time_step_sec"]) for h in histories]
    pairs = []
    for i, t in enumerate(times[0][:-1]):
        js = np.flatnonzero(np.isclose(t, times[1][:-1], rtol=1e-12, atol=0))
        if len(js):
            pairs.append((i, js[0]))
    pairs.append((-1, -1))
    profiles = []
    for pair in pairs:
        values = [
            profile(f, h["model_number"][j]) for f, h, j in zip((left, right), histories, pair, strict=True)
        ]
        delta = difference(*values)
        delta["stellar_seconds"] = [float(t[j]) for t, j in zip(times, pair, strict=True)]
        profiles.append(delta)
    result = dict(
        runs=runs,
        profiles=profiles,
        speedup={key: a[key] / b[key] for key in ("cpu", "step_cpu", "wall", "total", "step_wall") if key in a and b.get(key, 0) > 0},
    )
    if energy:
        if event:
            raise ValueError("Use a common time interval for integrated sources")
        result["fixed_mesh_sources"] = fixed_energy(left, right)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left", type=Path)
    parser.add_argument("right", type=Path)
    parser.add_argument("--event", action="store_true")
    parser.add_argument("--energy", action="store_true", help="Compare integrated sources on a fixed mesh")
    args = parser.parse_args()
    print(json.dumps(compare(args.left, args.right, args.event, args.energy), indent=2, allow_nan=False))
