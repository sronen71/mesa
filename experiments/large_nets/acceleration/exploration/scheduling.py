"""Predict long burns first on previously unseen MESA cases, without changing physics."""

import argparse
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from local import Device
from packets import load, read
from report import write


def predict(net, samples):
    import torch
    from neural import fit

    torch.use_deterministic_algorithms(True)
    torch.set_num_threads(4)
    blocks = []
    for case, path in samples:
        for idx, (n, m, w, _, dt, p, y) in enumerate(read(Path(path) / "device.packets")):
            assert (n, m, w) == (net.n, net.m, net.w) and np.all(y[:, 0] == 0)
            # Same initial information as a surrogate, but the target is
            # cost, so an erroneous extrapolation cannot change the ODE.
            x = np.column_stack(
                (
                    np.log(p[:, :2]),
                    p[:, 2],
                    np.full(len(p), np.log(dt)),
                    np.log(np.maximum(p[:, 3 : 3 + n], 0) + net.mass * net.const[8] * net.const[9]),
                )
            )
            blocks.append((case, idx, x, np.log(y[:, 2:3]), np.arange(len(x))))
    X = np.concatenate([b[2] for b in blocks])
    Y = np.concatenate([b[3] for b in blocks])
    zones = np.concatenate([b[4] for b in blocks])
    for tag, folder in samples:
        if tag not in ("silicon", "hot"):
            continue
        test = np.concatenate([np.full(len(b[2]), b[0] == tag) for b in blocks])
        valid = (~test) & ((zones // 32) % 5 == 0)
        y, _ = fit(X, Y, ~(test | valid), valid, test, 1, 100)
        start = 0
        for case, i, x, _, _ in blocks:
            if case == tag:
                np.save(Path(folder) / f"work-{i}.npy", y[start : start + len(x), 0])
                start += len(x)
        assert start == len(y)


def compare(net, device, case, folder):
    for i, (_, _, _, limit, dt, p, y) in enumerate(read(folder / "device.packets")):
        score = np.load(folder / f"work-{i}.npy")
        durations = y[:, 8] - y[:, 5]
        assert np.all(durations > 0) and np.all(np.diff(p[:, 0]) <= 0)
        # Use duration from the original independent trace as an optimistic
        # comparator, and rotate the launch order after a warm-up.
        order = [np.arange(len(y)), np.argsort(-score), np.argsort(-durations)]
        times = np.empty((3, 3))
        ref, _ = device.advance(p, dt, limit)
        np.testing.assert_array_equal(ref[:, 10:], y[:, 10:])
        for k in range(3):
            for j in np.roll(np.arange(3), k):
                seq = order[j]
                out, s = device.advance(p[seq], dt, limit)
                np.testing.assert_array_equal(out, ref[seq])
                times[k, j] = s
        yield dict(
            case=case,
            net=net.n,
            batch=i,
            dt=dt,
            count=len(y),
            temperature_rank=spearmanr(p[:, 0], durations).statistic,
            prediction_rank=spearmanr(score, durations).statistic,
            temperature_s=np.median(times[:, 0]),
            learning_s=np.median(times[:, 1]),
            measured_s=np.median(times[:, 2]),
            median_relative_spread=np.median(np.ptp(times, axis=0) / np.median(times, axis=0)),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("desc", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--predict", action="store_true")
    p.add_argument("--sample", nargs=2, action="append", required=True)
    opt = p.parse_args()
    net = load(opt.desc)
    if opt.predict:
        predict(net, opt.sample)
    else:
        device = Device(net, np.ones(net.m, bool), Path(f"local-{net.n}-2"))
        rows = []
        for case, folder in opt.sample:
            if case in ("silicon", "hot"):
                rows.extend(compare(net, device, case, Path(folder)))
                write(opt.out, rows)
                print(net.n, case, len(rows), flush=True)
