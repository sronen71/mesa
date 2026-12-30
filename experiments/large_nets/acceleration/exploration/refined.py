"""Replay captured split burns at two tighter tolerances on the same equations."""

import argparse
from pathlib import Path
import shutil
import numpy as np
from local import Device, GPU, compile_library
from gpu_variant import replace
from packets import read, load
from report import write


def compile_ref(net, folder, divisor, compat):
    src = folder.resolve() / "source"
    src.mkdir(parents=True, exist_ok=True)
    for name in ("runtime.cu", "zone.cuh"):
        shutil.copy(GPU / name, src / name)
    # Change only the integration tolerance. c[8] also specifies the
    # interpolation nodes of the already packed weak rates. Leave them fixed.
    replace(
        src / "zone.cuh",
        "double end = c[10], eps = c[8], odescal = c[9];",
        f"double end = c[10], eps = c[8]/{divisor}., odescal = c[9];",
    )
    compile_library(net, folder, compat, src)


def scaled_error(net, init, a, b):
    eps, scale = net.const[8:10]
    return (abs(a - b) / (eps * np.maximum(abs(init), scale * net.mass))).max(axis=1)


def evaluate(net, devices, case, folder):
    report = []
    for batch, (n, m, nw, limit, dt, p, orig) in enumerate(read(folder / "device.packets")):
        if (n, m, nw) != (net.n, net.m, net.w):
            raise ValueError("network mismatch")
        middle, high = [dev.advance(p, dt, limit)[0] for dev in devices]
        valid = (middle[:, 0] == 0) & (high[:, 0] == 0) & (orig[:, 0] == 0)
        x0 = p[:, 3 : 3 + n]
        err = scaled_error(net, x0, middle[:, 10:], high[:, 10:])
        orig_err = scaled_error(net, x0, orig[:, 10:], high[:, 10:])
        converged = valid & (err <= 1)
        np.savez(folder / f"ref-{batch}.npz", middle=middle, high=high, valid=converged)
        report.append(
            dict(
                case=case,
                net=n,
                batch=batch,
                dt=dt,
                count=len(p),
                solved=int(valid.sum()),
                converged=int(converged.sum()),
                nominal_in_budget=int((converged & (orig_err <= 1)).sum()),
                max_scaled_delta=err[valid].max(initial=0.0),
                max_loss_relative=(
                    abs(high[valid, 8] - middle[valid, 8]) / np.maximum(abs(high[valid, 8]), 1.0)
                ).max(initial=0.0),
            )
        )
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("desc", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--build", action="store_true")
    p.add_argument("--compat", type=Path)
    p.add_argument("--sample", nargs=2, action="append")
    args = p.parse_args()
    net = load(args.desc)
    devices = []
    for factor in (10, 100):
        d = Path(f"ref-{net.n}-{factor}")
        if args.build:
            compile_ref(net, d, factor, args.compat)
        else:
            devices.append(Device(net, np.ones(net.m, bool), d))
    if not args.build:
        records = []
        for case, folder in args.sample:
            part = evaluate(net, devices, case, Path(folder))
            print(case, sum(r["count"] for r in part), sum(r["converged"] for r in part), flush=True)
            records.extend(part)
            write(args.out, records)
