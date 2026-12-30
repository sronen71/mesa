"""Test independent groups rather than counting overlapping reversible pairs.

Choose a spanning forest of fast, balanced heavy-nucleus exchanges at the
start of a substep. Check coupled relaxation, then project the full result
onto the chosen fast manifold at fixed conserved totals. This deliberately
gives QSE the exact slow solution. Failed groups revert to all species.
"""

import argparse
from pathlib import Path
import numpy as np

from packets import load, coefficients, product
from qse import links
from report import write


def forest(left, right, idx, rank, n):
    parent = list(range(n))

    def root(j):
        while parent[j] != j:
            j = parent[j]
        return j

    chosen = []
    for j in idx[np.argsort(-rank[idx], kind="stable")]:
        a, b = root(left[j]), root(right[j])
        if a != b:
            parent[a] = b
            chosen.append(j)
    return np.array(chosen, int)


def geometry(stoich, x, mass, fw, rv, h):
    # Linearization of the restoring flux on the stoichiometric subspace.
    gram = stoich.T @ ((mass / x)[:, None] * stoich)
    scale = np.sqrt(h * np.minimum(fw, rv))
    eig = np.linalg.eigvalsh(gram * scale[:, None] * scale[None, :])
    return eig[0]


def reconstruct(s, y, logratio):
    """Simultaneous mass action equations with fixed screened coefficients.

    Use reaction extents for all updates, damp to stay in the positive cone,
    then check screened rates again at the projected state.
    """
    state = y.copy()
    for _ in range(8):
        r = logratio - s.T @ np.log(state / y)
        if np.max(abs(r)) < 1.0e-11:
            return state
        g = s.T @ ((1.0 / state)[:, None] * s)
        scale = 1.0 / np.sqrt(g.diagonal())
        try:
            xi = scale * np.linalg.solve(scale[:, None] * g * scale[None, :], r * scale)
        except np.linalg.LinAlgError:
            return None
        dy = s @ xi
        a = min(1.0, 0.95 / max(float((-dy / state).max()), 1.0e-30))
        state += a * dy
        if not np.isfinite(state).all() or state.min() <= 0:
            return None
    return None


def loss(net, packets, x):
    # Strong links conserve Ye. Recompute weak losses at the same Ye and
    # altered abundances, using the device table (per-molar units).
    u = 2 * np.log((x @ net.protons) / packets[:, 2]) / np.sqrt(net.const[8])
    data = packets[:, 3 + net.n + net.m :].reshape(len(x), 5, 2, net.w)
    w = np.arange(-2, 3)
    coeff = np.ones((len(x), 5))
    for j in w:
        rest = w != j
        coeff[:, rest] *= (u[:, None] - j) / (w[rest] - j)
    lam, q = np.einsum("ij,ijkm->kim", coeff, data)
    wi = net.weak >= 0
    parent = net.nuclides[wi, 0]
    return ((x[:, parent] / net.mass[parent]) * (lam * q)[:, net.weak[wi]]).sum(axis=1) * net.const[7]


def test(net, folder, case):
    with np.load(folder / "balance.npz") as d:
        active, exit_ok, x0, x1, dt, ids, k, work, fs, rs, ff, rr = [
            d[j] for j in ("entry", "exit_ok", "x0", "x1", "h", "ids", "k", "work", "fs", "rs", "ff", "rr")
        ]
    with np.load(folder / "substeps.npz") as d:
        p = d["p"]
    eps, scale = net.const[8:10]
    f, left, right = links(net)
    S = net.S[:, f].astype(float)
    dof = np.zeros(len(ids), int)
    trial = dof.copy()
    fast = dof.copy()
    checks = np.zeros_like(active)
    xnew = x1.copy()
    for i in np.flatnonzero(active.any(1)):
        indices = np.flatnonzero(active[i])
        chosen = forest(left, right, indices, np.minimum(fs[i], rs[i]), net.n)
        trial[i] = len(chosen)
        species = np.flatnonzero(np.any(S[:, chosen], axis=1))
        s = S[np.ix_(species, chosen)]
        mass = net.mass[species]
        before = x0[i, species]
        after = x1[i, species]
        if before.min() <= 0 or after.min() <= 0:
            continue
        if geometry(s, before, mass, fs[i, chosen], rs[i, chosen], dt[i]) < -np.log(eps):
            continue
        fast[i] = len(chosen)
        if not np.all(exit_ok[i, chosen]):
            continue
        if geometry(s, after, mass, ff[i, chosen], rr[i, chosen], dt[i]) < -np.log(eps):
            continue
        y = reconstruct(s, after / mass, np.log(ff[i, chosen] / rr[i, chosen]))
        if y is None:
            continue
        xnew[i, species] = y * mass
        checks[i, chosen] = True
        dof[i] = len(chosen)
    # Check screening after simultaneous projection and compare weak loss.
    dloss = np.zeros(len(ids))
    pick = np.flatnonzero(dof > 0)
    for start in range(0, len(pick), 256):
        sub = pick[start : start + 256]
        pkt = p[ids[sub]]
        flux = coefficients(net, pkt, xnew[sub]) * product(net, xnew[sub])
        ratio = abs(flux[:, f] - flux[:, f + 1]) / np.maximum(flux[:, f] + flux[:, f + 1], 1.0e-300)
        dof[sub[((ratio > eps) & checks[sub]).any(axis=1)]] = 0
        dloss[sub] = loss(net, pkt, xnew[sub]) - loss(net, pkt, x1[sub])
    accepted = dof > 0
    dx = xnew - x1
    err = np.max(abs(dx) / np.maximum(net.mass * scale, x0), axis=1)
    failed = (err > eps) & accepted
    # This is an optimistic ceiling. No real integrator can compare every
    # reconstruction with the correct slow result for free.
    dof[failed] = 0
    dx[dof == 0] = 0
    dloss[dof == 0] = 0
    de = dx @ net.energy - dt * dloss
    expected = (x1 - x0) @ net.energy
    w = work[:, 0]

    def avg(z):
        return float(np.average(z, weights=w))

    row = dict(
        case=case,
        net=net.n,
        zones=len(p),
        steps=len(ids),
        rhs=int(w.sum()),
        entry_share=avg(active.any(1)),
        entry_pairs=avg(active.sum(1)),
        independent=avg(trial),
        jointly_fast=avg(fast),
        projected_steps=int(accepted.sum()),
        excess_abundance_error=int(failed.sum()),
        multiple=int((dof > 1).sum()),
        admissible=avg(dof),
        max_group_rank=dof.max(),
        variable_saving=avg(dof / net.n),
        dense_lu_saving=avg(1.0 - (1.0 - dof / net.n) ** 3),
        max_mass_error=abs(dx.sum(1)).max(),
        max_ye_error=abs(dx @ net.protons).max(),
        max_X_error=abs(dx).max(),
        heat_abs_l1_fraction=abs(de).sum() / max(abs(expected).sum(), 1.0e-300),
        max_neutrino_delta=abs(dloss).max(),
    )
    print(
        case,
        net.n,
        "pairs %.2f independent %.2f jointly_fast %.2f admissible %.2f"
        % (row["entry_pairs"], avg(trial), avg(fast), avg(dof)),
        "multi",
        row["multiple"],
        "max",
        dof.max(),
        "dense fraction %.5f" % row["dense_lu_saving"],
        flush=True,
    )
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("descriptor", type=Path)
    ap.add_argument("--sample", nargs=2, action="append", required=True, metavar=("CASE", "FOLDER"))
    opt = ap.parse_args()
    net = load(opt.descriptor)
    rows = []
    for case, folder in opt.sample:
        rows.append(test(net, Path(folder), case))
        write(opt.out, rows)
