"""Collect rejected trials and compare states to a refined coupled reference."""

import argparse
import json
from pathlib import Path
import numpy as np
from report import write
from compare import profile, table


def metadata(d):
    return json.loads((d / "run.json").read_text())


def endpoint(d):
    m = metadata(d)
    t = table(d / "LOGS/history.data")
    p = profile(d, int(t["model_number"][-1]))
    keys = list(p)
    iso = keys[keys.index("burn_num_iters") + 1 : keys.index("zbar_div_abar")]
    assert len(iso) == m["net"]
    x = np.stack([p[k] for k in iso], axis=1)
    return (m["model_sha256"], sum(t["time_step_sec"]), x, p["logT"], p["logRho"])


def delta(a, b):
    return dict(
        zip(
            ("abs_X", "abs_logT", "abs_logRho"),
            (np.max(abs(l - r)) for l, r in zip(a, b, strict=True)),
            strict=True,
        )
    )


def collect(folders, controls):
    references = [endpoint(f) for f in controls]
    rows = []
    for f in folders:
        meta = metadata(f)
        r = json.loads((f / "trial.json").read_text())
        row = dict(case=meta["case"], sha256=meta["model_sha256"], **r)
        for sha, t, *ref in reversed(references):
            if (
                sha == row["sha256"]
                and np.isclose(t, r["dt"], rtol=1e-12, atol=0)
                and (f / "endpoint.bin").exists()
            ):
                n = r["zones"]
                z = np.fromfile(f / "endpoint.bin")
                trial = (
                    z[2 * n :].reshape(n, -1)[::-1],
                    z[:n][::-1] / np.log(10),
                    z[n : 2 * n][::-1] / np.log(10),
                )
                row.update(delta(trial, ref))
                break
        rows.append(row)
    for f in controls:
        sha, t, *state = endpoint(f)
        for sh, end, *ref in reversed(references):
            if sha == sh and np.isclose(t, end, rtol=1e-12, atol=0):
                m = metadata(f)
                rows.append(
                    dict(
                        case=m["case"],
                        sha256=sha,
                        variant=f"Euler-{m['steps']}",
                        dt=t,
                        zones=len(state[0]),
                        species=m["net"],
                        **delta(state, ref),
                    )
                )
                break
    keys = dict.fromkeys(k for row in rows for k in row)
    return [keys | r for r in rows]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("trials", type=Path, nargs="+")
    p.add_argument(
        "--controls",
        type=Path,
        nargs="+",
        default=[],
        help="From coarse to fine. Last matching run supplies reference",
    )
    a = p.parse_args()
    write(a.output, collect(a.trials, a.controls))
