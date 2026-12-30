"""Summarize the all-zone replay. References share the same starting state and duration."""

import argparse
import json
from pathlib import Path

import numpy as np


def grid(folder, reference_mode, reference_eps):
    with (folder / "initial.data").open() as f:
        model, nz, n, nr, _ = map(int, next(f).split())
        names = [next(f).split()[0] for _ in range(n)]
        initial = np.loadtxt(f, ndmin=2)
    metadata = json.loads((folder / "run.json").read_text())
    threshold = metadata.get("split") or 1e9
    cells = 1 + np.flatnonzero(initial[:, 2] >= threshold)
    data = np.loadtxt(folder / "burns.data", ndmin=2)
    if initial.shape != (nz, n + 4) or data.shape[1] != n + 21 or not np.isfinite(data).all():
        raise ValueError("Invalid input/output")
    if np.any(data[:, 3] != data[:, 4] + data[:, 5]) or np.any(data[:, 2] != 1):
        raise ValueError("Use one repeat with a complete substep trace")
    if np.any(data[:, 11] != data[:, 12]) or np.ptp(data[:, 10]) != 0:
        raise ValueError("Expected eps=odescal and a common interval")

    def rows(mode, eps):
        a = data[(data[:, 1] == mode) & (data[:, 11] == eps)]
        a = a[np.argsort(a[:, 0])]
        if not np.array_equal(a[:, 0], cells):
            raise ValueError(f"Expected one burn of every zone at or above {threshold:g} K")
        return a

    ref = rows(reference_mode, reference_eps)
    w = initial[cells - 1, 1]
    w = w / w.sum()
    batches = []
    for line in (folder / "log").read_text().splitlines():
        if not line.startswith("BATCH "):
            continue
        cell, mode, reps, dt, eps, floor, wall, cpu = map(float, line.split()[1:])
        if cell != 0 or reps != 1 or dt != ref[0, 10] or eps != floor:
            raise ValueError("Batch mismatch")
        y = rows(mode, eps)
        err = abs(y - ref)
        point = err[:, 21:].max(axis=1)
        j, k = np.unravel_index(err[:, 21:].argmax(), err[:, 21:].shape)

        def relative(i):
            scale = w @ abs(ref[:, i])
            return (w @ err[:, i]) / scale if scale > 0 else None

        batches.append(
            dict(
                mode=int(mode),
                tolerance=eps,
                wall=wall,
                cpu=cpu,
                worker_seconds=y[:, 13].sum(),
                lu_worker_seconds=y[:, 19].sum(),
                first_seconds=[y[:, 18].min(), y[:, 18].max()],
                steps=int(y[:, 4].sum()),
                max_steps=int(y[:, 4].max()),
                reduced=int(y[:, 5].sum()),
                reductions=int(y[:, 9].sum()),
                rhs=int(y[:, 6].sum()),
                jacobian=int(y[:, 7].sum()),
                lu=int(y[:, 8].sum()),
                worst_cell=int(cells[j]),
                isotope=names[k],
                max_X=point.max(),
                p95_X=np.quantile(point, 0.95),
                max_ye=err[:, 16].max(),
                mass_error=abs(y[:, 17] - 1).max(),
                min_X=y[:, 20].min(),
                heating_rel_l1=relative(14),
                nuclear_loss_rel_l1=relative(15),
            )
        )
    if not batches or len(batches) * len(cells) != len(data):
        raise ValueError("Missing batch timing or duplicate output")
    return dict(
        model=model,
        zones=nz,
        burned=len(cells),
        min_T=threshold,
        species=n,
        reactions=nr,
        reference=[reference_mode, reference_eps],
        interval=ref[0, 10],
        batches=batches,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--reference-mode", type=int, default=0)
    p.add_argument("--reference-eps", type=float, default=1e-7)
    a = p.parse_args()
    print(json.dumps(grid(a.folder, a.reference_mode, a.reference_eps), indent=2, allow_nan=False))
