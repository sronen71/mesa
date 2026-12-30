"""Independent heat contrast from terminal abundances and time-integrated mixing fluxes."""

import argparse
import json
from pathlib import Path

import numpy as np
from report import write
from compare import profile, table


def history(folder, descriptor):
    meta = json.loads((folder / "run.json").read_text())
    if meta["mesh"] != "fixed" or meta.get("bdf2"):
        raise ValueError("Require a fixed-mass, first-order experiment")
    with (descriptor / "initial.data").open() as f:
        n = int(next(f).split()[2])
        rows = [next(f).split() for _ in range(n)]
    names = [r[0] for r in rows]
    e = np.array([float(r[2]) for r in rows])
    hist = table(folder / "LOGS/history.data")
    t = hist["time_step_sec"]
    if not np.isclose(t.sum(), meta["duration"], rtol=1e-12, atol=0):
        raise ValueError("Incomplete interval")
    heat = 0.0
    loss = 0.0
    mixing = 0.0
    dm = None
    for model, h in zip(hist["model_number"], t, strict=True):
        p = profile(folder, model)
        if dm is None:
            dm = p["dm"]
        np.testing.assert_allclose(p["dm"], dm, rtol=1e-12, atol=0)
        keys = list(p)
        if keys[keys.index("burn_num_iters") + 1 : keys.index("zbar_div_abar")] != names:
            raise ValueError("Mismatched reaction network")
        x = np.stack([p[k] for k in names], axis=1)
        heat += h * dm * p["eps_nuc"]
        loss += h * dm * p["eps_nuc_neu_total"]
        # Following mix_info:set_dxdt_mix, the inner cell's outer
        # face gains sigma*(X_outer-X_inner), and its neighbor loses it.
        sig = np.where(p["log_sig_mix"][:-1] > -99.0, 10.0 ** p["log_sig_mix"][:-1], 0.0)
        flow = h * sig * (np.diff(x, axis=0) @ e)
        mixing += np.diff(np.r_[0.0, flow, 0.0])
    return dict(meta=meta, x=x, e=e, heat=heat, loss=loss, dm=dm, mixing=mixing)


def contrast(a, b):
    if any(a["meta"][k] != b["meta"][k] for k in ("model_sha256", "mlt", "duration", "net")):
        raise ValueError("Different problem")
    np.testing.assert_allclose(a["dm"], b["dm"], rtol=1e-12, atol=0)
    norm = sum(abs(a["heat"]))
    end = ((b["x"] - a["x"]) @ a["e"]) * a["dm"]
    transport = b["mixing"] - a["mixing"]
    loss = b["loss"] - a["loss"]
    inferred = end - transport - loss
    actual = b["heat"] - a["heat"]
    return dict(
        norm_erg=norm,
        endpoint_l1=sum(abs(end)) / norm,
        transport_l1=sum(abs(transport)) / norm,
        transport_net=sum(transport) / norm,
        loss_l1=sum(abs(loss)) / norm,
        inferred_l1=sum(abs(inferred)) / norm,
        reported_l1=sum(abs(actual)) / norm,
        residual_l1=sum(abs(inferred - actual)) / norm,
        inferred_signed=sum(inferred) / norm,
        reported_signed=sum(actual) / norm,
    )


def check(root, phase, n, descriptor, prefix, temperatures):
    def load(h, t):
        return history(root / f"{prefix}-{phase}-{n}-{h}-{t}", descriptor)

    ref = load(16, 0)
    for cap in (32, 16):
        for temp in temperatures:
            if cap == 16 and temp == 0:
                continue
            trial = load(cap, temp)
            yield dict(series=prefix, phase=phase, n=n, cap=cap, threshold_GK=temp, **contrast(ref, trial))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--prefix", default="late")
    ap.add_argument("--temperatures", type=int, nargs="+", default=[0, 1, 2, 4])
    ap.add_argument("--data", action="append", nargs=2, required=True, metavar=("NETWORK", "DESCRIPTOR"))
    args = ap.parse_args()
    write(
        args.out,
        [
            r
            for n, desc in args.data
            for phase in ["silicon", "hot"]
            for r in check(args.root, phase, int(n), Path(desc), args.prefix, args.temperatures)
        ],
    )
