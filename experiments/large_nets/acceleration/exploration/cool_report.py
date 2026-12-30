"""Compare guarded cool-layer omissions with full reaction and full mixing runs."""

import argparse
import json
from pathlib import Path
from report import project, write
import numpy as np
from compare import compare, inspect_run, table, profile


def counts(folder):
    rows = [line.split() for line in (folder / "log").read_text().splitlines() if line.startswith("COOL ")]
    if not rows:
        raise ValueError(f"Missing cool-layer trace in {folder}")
    return [sum(int(line[i]) for line in rows) for i in range(4, 8)]


def measure(control, trial, audit):
    meta = json.loads((trial / "run.json").read_text())
    if not meta["same_network"] or meta["mode"] != "combined":
        raise ValueError("Use the same late network in the hybrid driver")
    phase = "iron" if meta["case"] == "hot" else meta["case"]
    for folder in (control, audit):
        other = json.loads((folder / "run.json").read_text())
        if any(
            meta[k] != other[k]
            for k in ("model_sha256", "net", "mesh", "duration", "split", "gpu_mode", "mlt", "mode")
        ):
            raise ValueError("Mismatched controls")
    pair = compare(control, trial, energy=meta["mesh"] == "fixed")
    base, test = pair["runs"]
    checked = inspect_run(audit)
    if not np.isclose(checked["stellar_seconds"], base["stellar_seconds"], rtol=1.0e-12, atol=0):
        raise ValueError("Incomplete audit")
    if any(r["termination"] != "max_age" for r in [base, test, checked]):
        raise ValueError("Incomplete pair")
    a, t = counts(audit), counts(trial)
    row = dict(
        phase=phase,
        net=meta["net"],
        mesh=meta["mesh"],
        seconds=test["stellar_seconds"],
        audit_calls=sum(a),
        predicted_skips=a[2] + a[3],
        missed_activity=a[3],
        calls=sum(t),
        skipped=t[2],
        matched_profiles=len(pair["profiles"]),
    )
    for tag, run in [("base", base), ("trial", test)]:
        row.update(
            {
                f"{tag}_{k}": run[k]
                for k in ("step_wall", "step_cpu", "net", "retries", "iterations", "accepted", "rel_E_max")
            }
        )
    for key in (
        "abs_X",
        "abs_ye",
        "abs_entropy",
        "abs_logT",
        "heating_rel_l1",
        "nuclear_neutrino_rel_l1",
        "mixing_mismatch_msun",
    ):
        row[key] = max(p[key] for p in pair["profiles"])
    row.update(
        base_zones_min=base["zones"][0],
        base_zones_max=base["zones"][1],
        trial_zones_min=test["zones"][0],
        trial_zones_max=test["zones"][1],
        isotope=max(pair["profiles"], key=lambda p: p["abs_X"])["isotope"],
    )
    for key in ("core_abs_X", "core_abs_ye", "isotope_mass_l1_msun", "core_mixing_mismatch_msun"):
        row[key] = max(p[key] for p in pair["profiles"])
    peak = max(pair["profiles"], key=lambda p: p["abs_X"])
    samples = []
    for path, time in zip((control, trial), peak["stellar_seconds"], strict=True):
        h = table(path / "LOGS/history.data")
        step = np.argmin(abs(np.cumsum(h["time_step_sec"]) - time))
        values = profile(path, h["model_number"][step])
        faces = values["mass"]
        samples.append(((faces + np.r_[0.0, faces[:-1]]) / 2, values[row["isotope"]]))
    centers = np.union1d(samples[0][0], samples[1][0])
    delta = abs(np.interp(centers, *samples[0]) - np.interp(centers, *samples[1]))
    if not np.isclose(max(delta), row["abs_X"], rtol=1.0e-10, atol=1.0e-15):
        raise ValueError("Could not locate the peak abundance difference")
    row.update(peak_msun=centers[np.argmax(delta)], peak_time=peak["stellar_seconds"][0])
    row.update(integrated_rel_l1=pair.get("fixed_mesh_sources", {}).get("eps_nuc", {}).get("profile_rel_l1"))
    row.update(project(meta["net"], phase, test["step_wall"] / base["step_wall"]))
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument(
        "--pair", action="append", nargs=4, required=True, metavar=("RULE", "CONTROL", "TRIAL", "AUDIT")
    )
    args = ap.parse_args()
    write(args.out, [dict(rule=r, **measure(Path(c), Path(t), Path(a))) for r, c, t, a in args.pair])
