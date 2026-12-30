"""Compile the fixed sparsity pattern exported by bench.py --initial.

Work tables include *all* structurally possible couplings. No rate or
abundance from a training star is embedded in the device plan.
"""

import argparse
import re
from pathlib import Path
from collections import Counter, defaultdict
from math import factorial, prod

import numpy as np


class Network:
    def __init__(self, folder):
        base = Path(folder)
        lines = [s.split() for s in (base / "reactions.txt").read_text().splitlines()]
        self.n, self.m, self.w, s = map(int, lines[0][:4])
        if s != 4 or lines[0][4] != "F":
            raise ValueError("Only the standard Chugunov network is supported")
        if not 1 <= self.n <= 1024 or not 0 < self.w < 1024:
            raise ValueError("Network exceeds device format or lacks weak rates")
        self.const = np.array(lines[1], float)
        n, m, w = self.n, self.m, self.w
        self.labels = [l[-1] for l in lines[2 : n + 2]]
        self.z = np.array([l[1] for l in lines[2 : n + 2]], int)
        self.mass = np.array([l[2] for l in lines[2 : n + 2]], float)
        self.rxns = [l[-1] for l in lines[n + 2 :]]
        self.info = info = np.array([l[:22] for l in lines[n + 2 :]], int)
        assert np.array_equal(np.arange(1, m + 1), info[:, 0])
        if not all(re.fullmatch(r"[a-zA-Z0-9_+-]{1,64}", name) for name in self.labels + self.rxns):
            raise ValueError("Unexpected isotope or reaction name")
        if len(self.const) != 11 or not np.isfinite(self.const).all() or min(self.const[:10]) <= 0:
            raise ValueError("Invalid MESA constants or burn controls")

        def expand(v):
            return [int(i - 1) for k, i in v.reshape(-1, 2) for _ in range(k)]

        self.left = [expand(r[7:13]) for r in info]
        self.right = [expand(r[13:21]) for r in info]
        self.S = np.zeros((n, m), int)
        self.R = np.zeros((n, m), int)
        for i, (a, b) in enumerate(zip(self.left, self.right)):
            assert 1 <= len(a) <= 4 and 1 <= len(b) <= 5 and min(a + b) >= 0 and max(a + b) < n, (
                self.rxns[i],
                a,
                b,
            )
            for j in a:
                self.R[j, i] += 1
                self.S[j, i] -= 1
            for j in b:
                self.S[j, i] += 1
        assert not np.any(self.mass @ self.S)
        self.q = np.array([prod(factorial(x) for x in Counter(row).values()) for row in self.left])
        self.weak = info[:, 2] - 1
        # Exclude effective compound links with spectator nuclei. Their
        # abundance dependence does not follow from stoichiometry alone.
        if any(len(side) - 1 + r[3] != r[21] for side, r in zip(self.left, info, strict=True)):
            raise ValueError("Non-elementary reaction in this network")
        if np.any((self.weak < -1) | (self.weak >= w)):
            raise ValueError("Bad weak table index")
        self.Jmask = ((self.S != 0) @ (self.R.T != 0)) | np.eye(n, dtype=bool)


def layout(net):
    """Eliminate non-adjacent pivots together, tracking all structural fill."""
    n = net.n
    adj = net.Jmask.copy()
    live = np.ones(n, bool)
    groups = []
    while live.any():
        conn = adj | adj.T
        degree = conn[:, live].sum(1)
        subset = np.flatnonzero(live)
        avail = live.copy()
        rows = []
        order = subset[np.argsort(degree[subset] * n - subset, kind="stable")]
        for i in order:
            if avail[i]:
                rows.append(int(i))
                avail[conn[i]] = False
        live[rows] = False
        for i in rows:
            r = np.flatnonzero(live & adj[:, i])
            c = np.flatnonzero(live & adj[i, :])
            adj[np.ix_(r, c)] = True
        groups.append(rows)
    level = np.zeros(n, int)
    for i, g in enumerate(groups):
        level[g] = i
    left = np.where(level[:, None] > level[None, :], adj, False)
    right = np.where(level[:, None] < level[None, :], adj, False)
    return adj, groups, left, right


def tables(net):
    n, m, w = net.n, net.m, net.w
    definitions = {}
    data = []

    def tab(name, a):
        definitions[name] = len(data)
        data.extend(int(v) for v in np.asarray(a).ravel())

    def enc(a, b):
        assert 0 <= a < 65536 and 0 <= b < 32768
        return int(a) + 65536 * int(b)

    def lists(key, rows):
        ix = [0]
        for row in rows:
            ix.append(ix[-1] + len(row))
        tab(key + "P", ix)
        tab(key + "Q", [e for row in rows for e in row])

    adj, groups, L, U = layout(net)

    # A fixed row and column permutation puts independent pivots at the same level.
    def coords(mask):
        return [tuple(map(int, p)) for p in np.argwhere(mask)]

    slots = [(i, i) for i in range(n)] + coords(net.Jmask & ~np.eye(n, dtype=bool))
    nnz = len(slots)
    slots += coords(adj & ~net.Jmask)
    loc = {ij: k for k, ij in enumerate(slots)}
    assert len(loc) == len(slots)
    jrows = [[] for i in range(n)]
    for q, (i, j) in enumerate(slots[:nnz]):
        jrows[i].append(enc(q, j))
    lists("JROW", jrows)
    lists("LEVEL", groups)
    FWD = [[] for i in range(n)]
    BWD = [[] for i in range(n)]
    scaled = []
    changes = []
    products = []
    offsets = []
    for g in groups:
        batch = defaultdict(list)
        for p in g:
            r = np.flatnonzero(L[:, p])
            c = np.flatnonzero(U[p])
            for i in r:
                k = loc[i, p]
                scaled.append(enc(k, p))
                FWD[i].append(enc(k, p))
                for j in c:
                    batch[loc[i, j]].append(enc(k, loc[p, j]))
            for j in c:
                BWD[p].append(enc(loc[p, j], j))
        for k, val in sorted(batch.items(), key=lambda e: -len(e[1])):
            changes.append((enc(k, len(val)), len(products)))
            products.extend(val)
        offsets.append((len(scaled), len(changes)))
    tab("RANGES", [(0, 0)] + offsets)
    tab("SCALE", scaled)
    tab("CHANGE", changes)
    tab("PRODUCT", products)
    lists("FWD", FWD)
    lists("BWD", BWD)
    # Stoichiometry for reaction rates and their derivatives.
    screens = [(0, 0)]

    def screen(a, b):
        if min(a, b) <= 0:
            return 0
        p = tuple(sorted((int(a), int(b))))
        if p not in screens:
            screens.append(p)
        return screens.index(p)

    rxn = []
    pairs = []
    edges = [[] for _ in range(n)]
    deriv = [[] for _ in range(nnz)]
    for i in range(m):
        a, b, c = net.info[i, 4:7]
        if c < 0:
            sc1 = screen(a, b)
            sc2 = 0
        else:
            assert a == b == c
            sc1 = screen(b, c)
            sc2 = screen(a, b + c)
        assert net.info[i, 3] in (0, 1)
        v = net.left[i] + [n] * (4 - len(net.left[i]))
        rxn.append(
            [
                enc(v[0], v[1]),
                enc(v[2], v[3]),
                enc(sc1, sc2),
                enc(net.q[i], int(net.weak[i]) + 1 + 1024 * int(net.info[i, 3])),
            ]
        )
        if not (i > 0 and net.info[i - 1, 1] > 0):
            if net.info[i, 1] > 0:
                assert np.array_equal(net.S[:, i], -net.S[:, i + 1])
            pairs.append(enc(i, int(net.info[i, 1] > 0)))
            for row in np.flatnonzero(net.S[:, i]):
                edges[row].append(enc(len(pairs) - 1, int(net.S[row, i]) + 8))
        # k * multiplicity / factorial product times independent abundance terms
        for col in np.flatnonzero(net.R[:, i]):
            t = net.left[i].copy()
            t.remove(col)
            t += [n] * (3 - len(t))
            for row in np.flatnonzero(net.S[:, i]):
                coef = int(net.S[row, i] * net.R[col, i])
                deriv[loc[row, col]].append((enc(i, coef + 32), enc(t[0], t[1]), t[2]))
    tab("SCREEN", screens)
    tab("RXN", rxn)
    tab("PAIR", pairs)
    hubs = [i for i, row in enumerate(edges) if len(row) > 64]
    tab("HUBS", hubs)
    lists("RHS", edges)
    lists("DJ", deriv)
    active = [i for i, row in enumerate(deriv) if len(row) > 64]
    tab("JHUBS", active)
    # Extrapolation sequence and error controller in net_burn_support.
    seq = np.array([0, 2, 6, 10, 14, 22, 34, 50, 70])
    work = np.cumsum(seq) + 1.0
    alpha = np.zeros((8, 8))
    eps = net.const[-3]
    for h in range(2, 8):
        for k in range(1, h):
            alpha[k, h] = (0.25 * eps) ** (
                (work[k + 1] - work[h + 1]) / ((work[h + 1] - work[1] + 1) * (2 * k + 1))
            )
    work += n
    kmax = next((k for k in range(2, 7) if work[k + 1] > work[k] * alpha[k - 1, k]), 7)
    definitions.update(
        N=n,
        M=m,
        NW=w,
        NNZ=nnz,
        NLU=len(slots),
        NF=len(pairs),
        NS=len(screens),
        NH=len(hubs),
        NJH=len(active),
        LEVELS=len(groups),
        KMAX=kmax,
        THREADS=((n + 31) // 32) * 32,
    )
    constants = np.r_[
        net.const,
        net.mass,
        net.z,
        work,
        alpha.ravel(),
        [t ** (1 / 3) for t in range(max(max(p) for p in screens) + 1)],
    ]
    tab("SEQ", seq)
    sh = 8 * (len(slots) + 2 * len(pairs) + len(screens) + 5 * n + 1 + 32)
    return definitions, np.array(data, np.int32), constants, slots[:nnz], sh


def compile_network(folder, out):
    n = Network(folder)
    out.mkdir(parents=True, exist_ok=True)
    d, p, c, slots, sh = tables(n)
    if d["THREADS"] < d["NS"] or d["THREADS"] > 992:
        raise ValueError("Screening and reduction buffers do not fit a block")
    p.tofile(out / "plan.bin")
    c[10] = 0
    with (out / "plan.h").open("w") as f:
        for k, v in dict(d, SHMEM=sh, PLAN_BYTES=p.nbytes).items():
            print(f"constexpr int {k}={v};", file=f)
        print("static double constants[] = {" + ",".join(str(float(x)) for x in c) + "};", file=f)
    with (out / "guard.inc").open("w") as f:

        def wr(s):
            print("      " + s, file=f)

        wr(f"integer, parameter :: ns={n.n}, nr={n.m}, nw={n.w}, ni=3+ns+nr+10*nw, no=10+ns")
        wr("integer, save :: metadata(21,nr)")
        wr("character(64), save :: names(nr), nuclei(ns)")
        wr("real(dp), save :: masses(ns), charges(ns)")
        for i, (lab, z, a) in enumerate(zip(n.labels, n.z, n.mass), 1):
            wr(f"data nuclei({i}),charges({i}),masses({i}) /'{lab}',{z}d0,{int(a)}d0/")
        for i, (name, r) in enumerate(zip(n.rxns, n.info), 1):
            wr(f"data names({i}) /'{name}'/")
            wr(f"data metadata(:,{i}) /" + ",".join(str(int(v)) for v in r[1:]) + "/")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Build the plan with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="bench.py --initial output")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    compile_network(args.folder, args.out)
