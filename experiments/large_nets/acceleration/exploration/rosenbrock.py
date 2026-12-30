"""Single ROS2 trial. The benchmark stops immediately, before accepting a model."""

import os
import json
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bench


def inspect(folder):
    meta = json.loads((folder / "run.json").read_text())
    rows = [list(map(float, x.split())) for x in (folder / "trial.txt").read_text().splitlines()]
    (nz, n, dt, lo, hi, tol), *rows = rows
    assert n == meta["net"] and dt > 0
    out = dict(
        termination="unaccepted ROS2 trial",
        variant=os.environ["ROS_VARIANT"],
        dt=dt,
        zones=int(nz),
        species=int(n),
        xmin_limit=lo,
        mass_limit=hi,
        max_residual_limit=tol,
    )
    for i, name in enumerate(("stage", "end")):
        if len(rows) <= 2 * i:
            break
        j, xmin, mass, change = rows[2 * i]
        assert j == i + 1
        out.update({name + "_min": xmin, name + "_mass": mass, name + "_abs_dx": change})
        if len(rows) == 2 * i + 1:
            break
        density, lum, project = rows[2 * i + 1]
        out.update({name + "_density": density, name + "_lum": lum, name + "_clip": project})
    if (folder / "endpoint.bin").exists():
        arr = np.fromfile(folder / "endpoint.bin")
        assert len(arr) == (n + 2) * nz and np.isfinite(arr).all()
        out["screen"] = "large residual" if max(density, lum) > tol else "needs reference"
    else:
        out["screen"] = "abundance limit" if xmin < lo or mass > hi else "evaluation failed"
    (folder / "trial.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out, indent=2))
    raise SystemExit(0)  # The solver has deliberately stopped before advancing the star.


if __name__ == "__main__":
    bench.inspect_run = inspect
    bench.main()
