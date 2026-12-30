"""Include failed attempts and bound the benefit of choosing the faster integrator per zone."""

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from report import write, project
from packets import load


def summarize(folder):
    meta = json.loads((folder / "run.json").read_text())
    net = load(folder)
    with (folder / "initial.data").open() as f:
        initial = np.loadtxt(f, skiprows=net.n + 1)
    cells = np.flatnonzero(initial[:, 2] >= meta["split"]) + 1
    data = np.loadtxt(folder / "burns.data", ndmin=2)
    if not (
        np.isfinite(data).all()
        and np.all(data[:, 2] == 1)
        and np.ptp(data[:, 10]) == 0
        and np.all(data[:, 12] == 1e-5)
        and data.shape[1] == net.n + 21
    ):
        raise ValueError("wrong zone records")
    phase = "silicon" if meta["case"] == "silicon" else "iron"
    with (Path(__file__).resolve().parents[2] / "results" / f"calibration_{net.n}.csv").open() as f:
        (r,) = [r for r in csv.DictReader(f) if r["phase"] == phase]
    burn_weight = float(r["candidate_burn"]) / float(r["candidate_wall"])

    def rows(mode, eps):
        y = data[(data[:, 1] == mode) & (data[:, 11] == eps)]
        return y[y[:, 0].argsort()]

    base = rows(95, 1e-5)
    ref = rows(95, 1e-7)
    np.testing.assert_array_equal(base[:, 0], cells)
    np.testing.assert_array_equal(ref[:, 0], cells)
    batches = []
    for line in (folder / "log").read_text().splitlines():
        if not line.startswith("BATCH "):
            continue
        cell, mode, repeats, dt, eps, scale, wall, cpu = map(float, line.split()[1:])
        assert cell == 0 and repeats == 1 and dt == ref[0, 10] and scale == 1e-5
        a = rows(mode, eps)
        k = a[:, 0].astype(int)
        idx = np.searchsorted(cells, k)
        np.testing.assert_array_equal(cells[idx], k)
        assert len(k) == len(set(k))
        w = initial[k - 1, 1]
        x0 = initial[k - 1, 4:]
        delta = abs(a - ref[idx])
        budget = 1e-5 * np.maximum(x0, net.mass * scale)
        ok = (
            (delta[:, 21:] <= budget).all(axis=1)
            & (a[:, 20] >= -net.n * 128 * np.finfo(float).eps)
            & (abs(a[:, 17] - x0.sum(1)) <= 1e-10)
        )
        for col in (14, 15, 16):
            ok &= delta[:, col] <= np.maximum(abs(base[idx, col] - ref[idx, col]), 1e-5 * abs(ref[idx, col]))
        win = a[:, 13] < base[idx, 13]

        def oracle(mask):
            share = (base[idx[mask], 13] - a[mask, 13]).sum() / base[:, 13].sum()
            return project(net.n, phase, 1 - share * burn_weight)["change_pct"]

        def relative(key):
            return (w @ delta[:, key]) / (w @ abs(ref[idx, key]))

        batches.append(
            dict(
                phase=phase,
                net=net.n,
                model=meta["model_sha256"],
                dt=dt,
                method={95: "BD", 223: "BDF", 479: "linear", 735: "nonnegative", 991: "both"}[mode],
                eps=eps,
                scale=scale,
                attempted=len(cells),
                complete=len(a),
                failed=len(cells) - len(a),
                wall=wall,
                cpu=cpu,
                complete_steps=int(a[:, 4].sum()),
                complete_rhs=int(a[:, 6].sum()),
                complete_lu=int(a[:, 8].sum()),
                max_mass_error=abs(a[:, 17] - 1).max(),
                min_X=a[:, 20].min(),
                max_X_error=delta[:, 21:].max(),
                max_Ye_error=delta[:, 16].max(),
                heating_l1=relative(14),
                loss_l1=relative(15),
                in_budget=ok.sum(),
                faster=win.sum(),
                faster_in_budget=(win & ok).sum(),
                ideal_pct=oracle(win),
                screened_ideal_pct=oracle(win & ok),
            )
        )
    if sum(b["complete"] for b in batches) != len(data):
        raise ValueError("missing batch or repeated key")
    return batches


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("folders", type=Path, nargs="+")
    args = p.parse_args()
    result = []
    for folder in args.folders:
        result.extend(summarize(folder))
    write(args.out, result)
