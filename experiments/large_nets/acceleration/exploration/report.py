"""Check pairs and propagate changed stage costs through a frozen whole-run model."""

import argparse
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compare import compare


def write(path, rows):
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def weight(n, phase, case="grid"):
    with (HERE.parent / "results" / f"projection_{n}.csv").open() as f:
        (row,) = [
            r
            for r in csv.DictReader(f)
            if r["case"] == case and r["weighting"] == "zones" and r["post_iron_cap"].startswith("observed_")
        ]
    return float(row["projected_speed"]), float(row[phase + "_share"])


def project(n, phase, ratio):
    baseline, w = weight(n, phase)
    # Keep all other costs unchanged. This is a screen, not a new calibration.
    scale = 1 + w * (ratio - 1)
    return dict(share=w, prior=baseline, conditional=baseline / scale, change_pct=100 * (1 / scale - 1))


def batches(folder):
    records = [
        line.split() for line in (folder / "log").read_text().splitlines() if line.startswith("GPU_BATCH ")
    ]
    if not records:
        return 0, 0, 0
    return tuple(sum(int(line[i]) for line in records) for i in (5, 6, 10))


def paired(label, n, phase, left, right):
    match = compare(left, right)
    l, r = match["runs"]
    dh = match["profiles"]
    if any(run["termination"] != "max_age" for run in (l, r)):
        raise ValueError("Need a completed duration")
    row = dict(
        variant=label,
        net=n,
        phase=phase,
        seconds=l["stellar_seconds"],
        wall_base=l["step_wall"],
        wall_trial=r["step_wall"],
        burn_base=l["burn"],
        burn_trial=r["burn"],
        it_base=l["iterations"],
        it_trial=r["iterations"],
        retries_base=l["retries"],
        retries_trial=r["retries"],
    )
    for name, path in [("base", left), ("trial", right)]:
        gpu, accepted, errors = batches(path)
        row.update({name + "_gpu": gpu, name + "_accepted": accepted, name + "_device_errors": errors})
    row.update({key: max(z[key] for z in dh) for key in ["abs_X", "abs_ye", "heating_rel_l1", "abs_logT"]})
    row.update(project(n, phase, r["step_wall"] / l["step_wall"]))
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument(
        "--pair", nargs=5, action="append", required=True, metavar=("LABEL", "NET", "PHASE", "BASE", "TRIAL")
    )
    args = ap.parse_args()
    rows = [paired(label, int(n), phase, Path(l), Path(r)) for label, n, phase, l, r in args.pair]
    write(args.out, rows)
