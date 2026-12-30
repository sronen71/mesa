"""Count stellar models and zone work in Zenodo 5556959 (Laplace et al.).

Use the authors' joined history for the early work. The binary histories
restart their numbering after He depletion. The single-star O files already
include that part. Check the joined late portion against the last occurrence
of each stored late model number, so backups are never counted twice.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

YEAR = 31557600.0
PHASES = ("early", "oxygen", "silicon", "iron", "hot")


def load(path):
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def read_case(joined):
    tag = joined.name.removesuffix("-combined.npz")
    kind, mass = tag.split("-")
    d = load(joined)
    for key in ("model_number", "num_iters", "num_zones"):
        if not np.array_equal(d[key], d[key].astype(np.int64)) or min(d[key]) < 1:
            raise ValueError(f"{tag}: malformed {key}")
    n = len(d["model_number"])
    cc = joined.with_name(tag + "-cc.npz")
    if not cc.exists():
        status = "no_late_history"
        pre = n
    else:
        late = load(cc)
        numbers = late["model_number"]
        ordered, last = np.unique(numbers[::-1], return_index=True)
        last = len(numbers) - 1 - last
        pre = n - len(ordered)
        if pre < 1 or not np.array_equal(ordered + pre, d["model_number"][pre:]):
            raise ValueError(f"{tag}: late model numbers disagree")
        for key, values in late.items():
            if key not in ("star_age", "model_number"):
                np.testing.assert_allclose(d[key][pre:], values[last], rtol=1e-12, atol=0, err_msg=f"{tag}: {key}")
        status = "complete" if np.array_equal(d["model_number"], np.arange(1, n + 1)) else "history_gap"
    expected = sum(
        len(np.unique(load(joined.with_name(f"{tag}-{phase}.npz"))["model_number"]))
        for phase in (("he_depl", "o_depl") if kind == "binary" else ("o_depl",))
    )
    if pre != expected:
        raise ValueError(f"{tag}: inconsistent early history")
    temp = 10.0 ** (d["log_center_T"] - 9)
    dt = YEAR * 10.0 ** d["log_dt"]
    # fe_core_mass can cross zero several times. Identify the contiguous
    # terminal positive stretch. No claim of identical definitions in MESA VI.
    zeros = np.flatnonzero(d["fe_core_mass"][pre:] <= 0)
    start = pre + (zeros[-1] + 1 if zeros.size else 0)
    i = np.arange(n)
    hot = (i >= pre) & (temp >= 7)
    meta = dict(
        case=tag, family=kind, mass_label=mass.replace("p", "."), status=status, stored=n,
        early=pre, late=n - pre, after_iron=n - start, above_7GK=int(hot.sum()),
        seconds_late=float(dt[pre:].sum()), seconds_after_iron=float(dt[start:].sum()),
        seconds_above_7GK=float(dt[hot].sum()),
        median_dt_above_7GK=float(np.median(dt[hot])) if hot.any() else "",
        late_retries_at_end=int(d["num_retries"][-1]) if n > pre else "",
    )
    pre_iron = (i >= pre) & (i < start)
    # These are temperature bins for assigning cost proxies, not reaction
    # identifications. The same grouping is used for all stars.
    masks = (i < pre, pre_iron & (temp < 3), pre_iron & (temp >= 3), (i >= start) & ~hot, (i >= start) & hot)
    if not np.all(np.sum(masks, axis=0) == 1):
        raise ValueError("Stages do not partition the history")
    result = []
    for phase, mask in zip(PHASES, masks, strict=True):
        z, it = d["num_zones"][mask], d["num_iters"][mask]
        result.append(dict(case=tag, status=status, phase=phase, models=len(z),
                           zone_steps=int(z.sum()), iterations=int(it.sum()), zone_iterations=int(z @ it),
                           seconds=float(dt[mask].sum())))
    return meta, result


def save(path, rows):
    if not rows:
        raise ValueError("No matching histories")
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("series", type=Path, help="Output directory from archive.py")
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    rows, work = [], []
    for name in sorted(args.series.glob("*-combined.npz")):
        meta, phases = read_case(name)
        rows.append(meta)
        work.extend(phases)
    save(args.out / "phase_counts.csv", rows)
    save(args.out / "phase_work.csv", work)
    good = [r for r in rows if r["status"] == "complete"]
    print(f"{len(good)} complete sequences of {len(rows)}")
    for group in ("single", "binary"):
        selected = [r for r in good if r["family"] == group]
        if selected:
            print(group, "median late fraction", np.median([r["late"]/r["stored"] for r in selected]),
                  "median 7 GK fraction of late",np.median([r["above_7GK"]/r["late"] for r in selected]))


if __name__ == "__main__":
    main()
