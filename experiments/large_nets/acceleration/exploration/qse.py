"""Test heavy-particle quasi-equilibrium on actual accepted burn substeps.

The full trajectory supplies the conserved totals. This gives an optimistic
test of whether a reduced integration could reconstruct the state, not a
measurement of a reduced burn's execution time.
"""

import argparse
from pathlib import Path
import numpy as np
from packets import load, coefficients, product


def links(net):
    """Strong reversible exchanges converting one heavy nucleus to another."""
    heavy = net.mass >= 12
    f = net.forward
    selected = (net.R[heavy][:, f].sum(0) == 1) & (net.R[heavy][:, f + 1].sum(0) == 1)
    selected &= net.z @ net.S[:, f] == 0
    selected &= (net.weak[f] < 0) & (net.weak[f + 1] < 0)
    f = f[selected]
    left = (net.R[:, f] * heavy[:, None]).argmax(0)
    right = (net.R[:, f + 1] * heavy[:, None]).argmax(0)
    assert np.all(left != right)
    assert np.array_equal(net.S[:, f], net.R[:, f + 1] - net.R[:, f])
    return f, left, right


def flows(net, p, state, h, f):
    """Single-pair contraction rate in extent coordinates near balance."""
    n = len(state)
    forward = np.zeros((n, len(f)))
    reverse = np.zeros_like(forward)
    stiffness = np.zeros_like(forward)
    s2 = net.S[:, f].astype(float) ** 2
    for first in range(0, n, 384):
        sl = slice(first, min(n, first + 384))
        x = state[sl]
        rates = coefficients(net, p[sl], x) * product(net, x)
        fw = forward[sl] = rates[:, f]
        rv = reverse[sl] = rates[:, f + 1]
        m = np.minimum(fw, rv)
        stiffness[sl] = h[sl, None] * m * ((1 / np.maximum(1e-30, x / net.mass)) @ s2)
    return forward, reverse, stiffness


def prepare(folder, net):
    with np.load(folder / "substeps.npz") as d:
        states, counts, p = d["states"], d["steps"], d["p"]
    ids, k = np.nonzero(np.arange(states.shape[1])[None, :] < counts[:, None])
    h = states[ids, k, 0]
    x0 = p[ids, 3 : net.n + 3]
    x1 = states[ids, k, 3:]
    x0[k > 0] = states[ids[k > 0], k[k > 0] - 1, 3:]
    work = states[ids, k, 1:3].copy()
    work[k > 0] -= states[ids[k > 0], k[k > 0] - 1, 1:3]
    f, _, _ = links(net)
    # Only recompute rates at the initial state for the first substep.
    ff, rr, st = flows(net, p[ids], x1, h, f)
    i = k == 0
    first = flows(net, p[ids[i]], x0[i], h[i], f)
    fs = np.roll(ff, 1, axis=0)
    rs = np.roll(rr, 1, axis=0)
    fast = np.roll(st / np.maximum(h[:, None], 1e-300), 1, axis=0) * h[:, None]
    fs[i], rs[i], fast[i] = first
    eps, scale = net.const[8:10]
    # Require relaxation by at least eps during h and a nontrivial
    # reaction traffic. Check balance at the beginning and independently
    # check whether it survived to the next accepted state.
    merit = np.abs(fs - rs) / np.maximum(fs + rs, 1e-300)
    end = np.abs(ff - rr) / np.maximum(ff + rr, 1e-300)
    visible = np.minimum(fs, rs) * h[:, None] * net.transfer[f] > eps * scale
    active = (fast >= -np.log(eps)) & visible
    entry = active & (merit <= eps)
    exit_ok = (st >= -np.log(eps)) & (end <= eps)
    np.savez(
        folder / "balance.npz",
        entry=entry,
        exit_ok=exit_ok,
        active=active,
        fast=fast,
        x0=x0,
        x1=x1,
        h=h,
        ids=ids,
        k=k,
        work=work,
        fs=fs,
        rs=rs,
        ff=ff,
        rr=rr,
    )
    print(
        folder,
        len(k),
        len(f),
        "entry, persistent, relaxed",
        *(
            np.round((w[:, None] * work).sum(0) / work.sum(0), 4)
            for w in [entry.any(1), (entry & exit_ok).any(1), (active & (merit < np.sqrt(eps))).any(1)]
        ),
        "max",
        entry.sum(1).max(),
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("descriptor", type=Path)
    args = ap.parse_args()
    prepare(args.folder, load(args.descriptor))
