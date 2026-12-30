"""Test LAPACK iterative refinement on saved stellar and split-burn systems.

Set OPENBLAS_NUM_THREADS=1 and pin one core. I/O, residual checking and
allocation of workspaces are excluded equally for both LAPACK drivers.
"""

import argparse
import csv
import ctypes as ct
from pathlib import Path
import time

import numpy as np


def systems(matrix, shifts, count):
    n, nz, h, model = map(int, np.fromfile(matrix, np.int32, 4))
    s = n - h
    blocks = np.memmap(matrix, "f8", "r", 16, shape=(3, nz, n, n))
    rhs = np.memmap(matrix, "f8", "r", 16 + 24 * nz * n * n, shape=(nz, n))
    # Local Schur elimination requires no lower or upper chemical entries.
    local = np.ones(nz, bool)
    for k in range(nz):
        local[k] = not (np.any(blocks[0, k, :, h:]) or np.any(blocks[2, k, :, h:]))
    idx = np.flatnonzero(local)
    if len(idx):
        take = idx[np.linspace(0, len(idx) - 1, min(count, len(idx)), dtype=int)]
        d = blocks[1, take].transpose(0, 2, 1)
        b = np.concatenate((-d[:, h:, :h], rhs[take, h:, None]), axis=2)
        yield model, "chemical", d[:, h:, h:].copy(), b
    if shifts:
        assert np.fromfile(shifts, np.int32, 1)[0] == s
        record = np.dtype(
            [
                ("order", "i4"),
                ("steps", "i4"),
                ("h", "f8"),
                ("jac", "f8", (s, s)),
                ("rhs", "f8", s),
                ("x", "f8", s),
            ]
        )
        samples = np.memmap(shifts, record, "r", 8)
        take = np.linspace(0, len(samples) - 1, min(count, len(samples)), dtype=int)
        r = samples[take]
        a = np.eye(s)[None] - r["h"][:, None, None] * r["jac"].transpose(0, 2, 1)
        yield model, "burn", a, r["rhs"][:, :, None].copy()


def solve_batch(a, b, lib, mixed, repeat):
    count, width, nrhs = b.shape
    mats = np.ascontiguousarray(a.transpose(0, 2, 1))
    right = np.ascontiguousarray(b.transpose(0, 2, 1))
    aa, bb = np.empty_like(mats), np.empty_like(right)
    xx = np.empty_like(right) if mixed else bb
    piv = np.empty(width, np.int32)
    work = np.empty(width * nrhs)
    single = np.empty(width * (width + nrhs), np.float32)
    n, k, info, it = map(ct.c_int, [width, nrhs, 0, 0])
    pn, pk, pi, pt = map(ct.byref, (n, k, info, it))

    def ptr(v):
        return ct.c_void_p(v.ctypes.data)

    solve = lib.dsgesv_ if mixed else lib.dgesv_
    args = []
    for j in range(count):
        if mixed:
            args.append(
                (
                    pn,
                    pk,
                    ptr(aa[j]),
                    pn,
                    ptr(piv),
                    ptr(bb[j]),
                    pn,
                    ptr(xx[j]),
                    pn,
                    ptr(work),
                    ptr(single),
                    pt,
                    pi,
                )
            )
        else:
            args.append((pn, pk, ptr(aa[j]), pn, ptr(piv), ptr(bb[j]), pn, pi))
    solve.restype = None
    times = []
    for _ in range(repeat + 1):
        iterations = []
        start = time.perf_counter()
        aa[:] = mats
        bb[:] = right
        for arg in args:
            solve(*arg)
            if info.value:
                raise ArithmeticError(info.value)
            iterations.append(it.value)
        times.append(time.perf_counter() - start)
    x = xx.transpose(0, 2, 1)
    return x, np.median(times[1:]), np.array(iterations)


def residual(a, b, x):
    scale = abs(b) + abs(a) @ abs(x)
    return (abs(b - a @ x) / (1.0 + scale)).max(axis=(1, 2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--sample", nargs=3, action="append", metavar=("LABEL", "MATRIX", "SHIFTS_OR_DASH"), required=True
    )
    p.add_argument("--lapack", default="libopenblas.so.0")
    p.add_argument("--count", type=int, default=384)
    p.add_argument("--repeat", type=int, default=5)
    opt = p.parse_args()
    lib = ct.CDLL(opt.lapack)
    rows = []
    for label, matrix, shifts in opt.sample:
        for model, kind, a, b in systems(matrix, None if shifts == "-" else shifts, opt.count):
            ref, t64, _ = solve_batch(a, b, lib, False, opt.repeat)
            x, tm, it = solve_batch(a, b, lib, True, opt.repeat)
            er, em = residual(a, b, ref), residual(a, b, x)
            tol = 128 * b.shape[1] * np.finfo(float).eps
            dx = abs(x - ref).max(axis=(1, 2)) / np.maximum(1.0e-300, abs(ref).max(axis=(1, 2)))
            finite = np.isfinite(dx) & np.isfinite(em)
            row = dict(
                case=label,
                model=model,
                system=kind,
                n=b.shape[1],
                rhs=b.shape[2],
                count=len(a),
                fp64_ms=1000 * t64,
                mixed_ms=1000 * tm,
                relative_speed=t64 / tm,
                fallbacks=int((it < 0).sum()),
                refinements=int(it[it >= 0].sum()),
                fp64_over_tol=int((er > tol).sum()),
                mixed_over_tol=int(((em > tol) | ~finite).sum()),
                nonfinite=int((~finite).sum()),
                extra_failures=int((((em > tol) | ~finite) & (er <= tol)).sum()),
                max_rel_difference=float(dx[finite].max(initial=0.0)),
                fp64_residual=float(er.max()),
                mixed_residual=float(em[finite].max(initial=0.0)),
            )
            print(label, kind, round(t64 / tm, 3), row["fallbacks"], row["extra_failures"], flush=True)
            rows.append(row)
    with opt.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
