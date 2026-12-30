"""Compare independent and joint mesh / time refinements at a common endpoint."""

import argparse
import json
import math
from pathlib import Path
import numpy as np
from report import project, write
from compare import difference, inspect_run, profile, shell, table

METRICS = [
    "abs_X",
    "core_abs_X",
    "isotope_mass_l1_msun",
    "abs_ye",
    "core_abs_ye",
    "abs_logT",
    "abs_logRho",
    "abs_entropy",
    "core_abs_entropy",
    "mixing_mismatch_msun",
    "core_mixing_mismatch_msun",
    "heating_rel_l1",
    "thermal_neutrino_rel_l1",
    "nuclear_neutrino_rel_l1",
    "luminosity_rel_l1",
    "peak_shift",
    "width_change",
]


def endpoint(folder):
    meta = json.loads((folder / "run.json").read_text())
    run = inspect_run(folder)
    hist = table(folder / "LOGS/history.data")
    if run["termination"] != "max_age":
        raise ValueError(f"Incomplete {folder}")
    if not math.isclose(run["stellar_seconds"], meta["duration"], rel_tol=1e-12):
        raise ValueError(f"Unequal elapsed time {folder}: {run['stellar_seconds']}")
    prof = profile(folder, hist["model_number"][-1])
    log = (folder / "log").read_text().splitlines()
    caps = [line.split() for line in log if line.startswith("CURVATURE ")]
    zid = list(prof)
    iso = [z for z in zid[zid.index("burn_num_iters") + 1 : zid.index("zbar_div_abar")] if z != "velocity"]
    extra = dict(
        mean_zones=float(np.mean(hist["num_zones"])),
        first_dt=hist["time_step_sec"][0],
        final_zones=int(hist["num_zones"][-1]),
        caps=sum(float(c[3]) > float(c[4]) for c in caps),
        mass_drift=max(abs(sum(prof[z] for z in iso) - 1)),
        min_X=min(min(prof[z]) for z in iso),
    )
    return meta, run, prof, extra


def metrics(a, b):
    dif = difference(a, b)
    p, q = shell(a), shell(b)
    if not p or not q:
        raise ValueError("No positive heating source")
    dif.update(peak_shift=abs(p[0] - q[0]), width_change=abs(p[1] - q[1]))
    return {key: dif[key] for key in METRICS}


def check(root, phase, n, controls):
    specs = [("meshbase", 128), ("meshbase", 64), ("meshfine", 128), ("meshfine", 64)]
    if not controls:
        specs.extend(("c-" + t, 128) for t in ("space", "time", "both"))
    data = [endpoint(root / f"{t}-{phase}-{n}-{h}") for t, h in specs]
    base = data[0][1]
    ref = data[3][2]
    delta = [metrics(ref, d[2]) for d in data]
    # A coarse screening envelope only. Inspect each dimension separately
    # and don't let agreement in one diagnostic cancel an error in another.
    bounds = {key: max(d[key] for d in delta[:3]) for key in METRICS}
    for (tag, h), (meta, run, prof, extra), err in zip(specs, data, delta, strict=True):
        if any(meta[k] != data[0][0][k] for k in ("model_sha256", "net", "split", "mlt", "mode", "duration")):
            raise ValueError("Mismatched restarts")
        over = [k for k in METRICS if err[k] > bounds[k]]
        row = dict(
            phase=phase,
            n=n,
            strategy=tag.removeprefix("c-"),
            cap=h,
            outside=len(over),
            failed=" ".join(over),
            **extra,
        )
        row.update(
            {
                k: run[k]
                for k in (
                    "stellar_seconds",
                    "step_wall",
                    "step_cpu",
                    "accepted",
                    "retries",
                    "iterations",
                    "rel_E_max",
                    "rel_run_E",
                )
            }
        )
        row.update(err)
        row.update(project(n, "iron" if phase == "hot" else phase, run["step_wall"] / base["step_wall"]))
        yield row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--controls", action="store_true")
    args = ap.parse_args()
    write(
        args.out,
        [r for n in (128, 204) for p in ("silicon", "hot") for r in check(args.root, p, n, args.controls)],
    )
