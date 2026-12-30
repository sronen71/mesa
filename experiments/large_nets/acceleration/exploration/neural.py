"""Constrained neural burn surrogate, held-out stellar cases and fallback tests."""

import argparse
import copy
from pathlib import Path

import numpy as np
import torch
from torch import nn

from equilibrium import loss
from packets import load, read
from refined import scaled_error
from report import write


def dataset(net, folders):
    rows = []
    for case, folder in folders:
        folder = Path(folder)
        for i, (n, m, w, _, h, p, nominal) in enumerate(read(folder / "device.packets")):
            assert (n, m, w) == (net.n, net.m, net.w)
            with np.load(folder / f"ref-{i}.npz") as d:
                use = d["valid"]
                high = d["high"][use]
                mid = d["middle"][use]
            ids = np.flatnonzero(use)
            x = p[use, 3 : 3 + n]
            end = high[:, 10:]
            chk = loss(net, p[use], end)
            np.testing.assert_allclose(chk, high[:, 8], rtol=1e-9, atol=1e-10)
            rows.append(
                dict(
                    case=np.repeat(case, len(x)),
                    batch=np.full(len(x), i),
                    zone=ids,
                    dt=np.full(len(x), h),
                    T=p[use, 0],
                    rho=p[use, 1],
                    init=x,
                    end=end,
                    loss=high[:, 8],
                    mid=mid[:, 10:],
                    mid_loss=mid[:, 8],
                    nominal=nominal[use, 10:],
                    nominal_loss=loss(net, p[use], nominal[use, 10:]),
                    calls=nominal[use, 2],
                )
            )
    return {key: np.concatenate([r[key] for r in rows]) for key in rows[0]}


def transform(net, d):
    # Predict the change in log abundance with a floor at the absolute
    # integration budget. A residual of zero gives the original abundance.
    floor = net.mass * net.const[8] * net.const[9]
    x = d["init"]
    logx = np.log(np.maximum(0.0, x) + floor)
    features = np.column_stack((np.log(d["T"]), np.log(d["rho"]), np.log(d["dt"]), x @ net.protons, logx))
    targets = np.column_stack((np.log(np.maximum(d["end"], 0.0) + floor) - logx, np.log1p(d["loss"])))
    return features, targets, floor


def fit(x, y, train, valid, test, seed, epochs):
    torch.manual_seed(seed)

    # Train-only normalization. Cap the inverse standard deviation of
    # nearly constant trace species to avoid huge extrapolation errors.
    def scale(a):
        avg = a[train].mean(0)
        sigma = np.maximum(1e-3, a[train].std(0))
        return torch.as_tensor((a - avg) / sigma, dtype=torch.float32), avg, sigma

    inputs, _, _ = scale(x)
    outputs, avg, dev = scale(y)
    dim = 2 ** int(np.ceil(np.log2(x.shape[1])))
    model = nn.Sequential(
        nn.Linear(x.shape[1], dim),
        nn.ReLU(),
        nn.Linear(dim, dim),
        nn.ReLU(),
        nn.Linear(dim, dim),
        nn.ReLU(),
        nn.Linear(dim, y.shape[1]),
    )
    opt = torch.optim.AdamW(model.parameters())
    objective = nn.SmoothL1Loss()
    score = float("inf")
    train_idx = torch.tensor(np.flatnonzero(train))
    val_x, val_y = inputs[valid], outputs[valid]
    best = None
    for epoch in range(epochs):
        for idx in train_idx[torch.randperm(len(train_idx))].split(256):
            opt.zero_grad()
            error = objective(model(inputs[idx]), outputs[idx])
            error.backward()
            opt.step()
        with torch.no_grad():
            v = float(objective(model(val_x), val_y))
        if v < score:
            score = v
            best = (epoch, copy.deepcopy(model.state_dict()))
        if epoch - best[0] >= 12:
            break
    model.load_state_dict(best[1])
    with torch.no_grad():
        result = model(inputs[test]).numpy().astype(float) * dev + avg
    return result, best[0] + 1


def decode(x, pred, floor):
    # Reconstruct in FP64. Reject excursions outside floating-point range.
    logits = np.log(np.maximum(x, 0) + floor) + pred[:, :-1]
    abundance = np.maximum(0, np.exp(np.clip(logits, -700, 0)) - floor)
    total = abundance.sum(1)
    valid = (total > 0) & np.isfinite(pred).all(1) & (np.max(logits, 1) <= 0) & (pred[:, -1] < 700)
    abundance *= (x.sum(1) / np.where(total > 0, total, 1))[:, None]
    cooling = np.maximum(0, np.expm1(np.clip(pred[:, -1], -700, 700)))
    return abundance, cooling, valid


def evaluate(net, d, hold, epochs):
    inputs, outputs, floor = transform(net, d)
    if hold == "future":
        test = (d["case"] == "silicon") & (d["batch"] > 0)
    else:
        test = d["case"] == hold
    # Never train or stop on the held-out case. Reserve contiguous groups of
    # zones for early stopping within the other trajectories.
    valid = (~test) & ((d["zone"] // 32) % 5 == 0)
    train = ~(test | valid)
    estimates = []
    stopping = []
    for seed in [1, 2, 3]:
        result, epoch = fit(inputs, outputs, train, valid, test, seed, epochs)
        estimates.append(result)
        stopping.append(epoch)
    sample = {k: v[test] for k, v in d.items()}
    x = sample["init"]
    truth = sample["end"]
    dt = sample["dt"]
    cooling = sample["loss"]
    heat = (truth - x) @ net.energy / dt - cooling
    predicted, nu, ok = decode(x, np.median(estimates, axis=0), floor)
    members = [decode(x, p, floor) for p in estimates]
    agree = np.logical_and.reduce(
        [
            v
            & (scaled_error(net, x, a, predicted) <= 1)
            & (abs(b - nu) <= net.const[8] * np.maximum(abs(nu), 1))
            for a, b, v in members
        ]
    )

    # Grant the learned model the larger of the nominal solver errors
    # and its configured local tolerance, separately on each channel.
    def eps_channel(func, ref):
        return np.maximum.reduce(
            [abs(func(k) - ref) for k in ["mid", "nominal"]] + [net.const[8] * np.maximum(1, abs(ref))]
        )

    heat_tol = eps_channel(lambda k: (sample[k] - x) @ net.energy / dt - sample[k + "_loss"], heat)
    loss_tol = eps_channel(lambda k: sample[k + "_loss"], cooling)
    errors = []
    for method, a, b, allowed in [
        ("frozen_X_true_loss", x, cooling, np.ones(len(x), bool)),
        ("nominal", sample["nominal"], sample["nominal_loss"], np.ones(len(x), bool)),
        ("neural", predicted, nu, ok),
    ]:
        delta = scaled_error(net, x, a, truth)
        change = (a - truth) @ net.energy / dt - (b - cooling)
        ye = abs((a - truth) @ net.protons)
        mass = abs((a - x).sum(1))
        passes = (
            (delta <= 1)
            & (ye <= net.const[8])
            & (mass <= net.const[8] * net.const[9])
            & (abs(change) <= heat_tol)
            & (abs(b - cooling) <= loss_tol)
            & allowed
        )
        weight = sample["calls"]
        accepted = agree & allowed if method == "neural" else allowed
        errors.append(
            dict(
                net=net.n,
                holdout=hold,
                method=method,
                train=int(train.sum()),
                valid=int(valid.sum()),
                test=len(x),
                best_epochs="/".join(map(str, stopping)) if method == "neural" else "",
                abundance_ok=int((delta <= 1).sum()),
                physics_ok=int(passes.sum()),
                gated=int(accepted.sum()),
                false_accepts=int((accepted & ~passes).sum()),
                oracle_rhs_share=weight[passes].sum() / weight.sum(),
                median_scaled_error=np.median(delta),
                max_X=abs(a - truth).max(),
                max_Ye=ye.max(),
                max_mass=mass.max(),
                heat_l1=abs(change).sum() / abs(heat).sum(),
                loss_l1=abs(b - cooling).sum() / abs(cooling).sum(),
            )
        )
    return errors


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("desc", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--sample", nargs=2, action="append", required=True)
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    torch.use_deterministic_algorithms(True)
    net = load(a.desc)
    d = dataset(net, a.sample)
    records = []
    for case in [s[0] for s in a.sample] + ["future"]:
        rows = evaluate(net, d, case, a.epochs)
        records += rows
        print(case, rows[-1], flush=True)
        write(a.out, records)
