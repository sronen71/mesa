"""Explore reaction subsets on full, real MESA device inputs.

Only the first silicon batch creates masks. A held-out zone must satisfy the
entry flux budget or it uses the full plan. Recheck at the endpoint and
compare all successful zones against a full-network integration. Endpoint
checks cannot detect every intermediate excursion.
"""

import argparse
import copy
import ctypes as ct
import os
import shlex
import subprocess as sp
from pathlib import Path

import numpy as np
from packets import batches, load, coefficients, product
from plan import tables
from report import write

GPU = Path(__file__).resolve().parents[1] / "gpu"


def flux_budget(net, p, x, dt):
    # Change in the mass-fraction 1-norm if these absolute reaction flows
    # persisted for an interval. No cancellation of forward/reverse rates.
    return coefficients(net, p, x) * product(net, x) * net.transfer * dt


def masks(net, folder):
    _, dt, p, y = next(batches(folder, net))
    valid = y[:, 0] == 0
    p = p[valid]
    b = flux_budget(net, p, p[:, 3 : 3 + net.n], dt)
    active = (b > net.const[8] * net.const[9] / net.m) | (net.weak >= 0)
    f = net.forward
    active[:, f] = active[:, f + 1] = active[:, f] | active[:, f + 1]
    # Two nested static sparsity patterns. Union over the lower half of
    # activity counts and over the entire batch, without any T or mass cut.
    return [active[active.sum(1) <= np.median(active.sum(1))].any(0), active.any(0), np.ones(net.m, bool)]


def subset(net, mask):
    assert np.all(mask[net.weak >= 0])
    assert np.array_equal(mask[net.forward], mask[net.forward + 1])
    local = copy.copy(net)
    local.m = int(mask.sum())
    local.info = net.info[mask].copy()
    local.info[:, 0] = np.arange(1, local.m + 1)
    for name in ("left", "right", "rxns"):
        setattr(local, name, [getattr(net, name)[i] for i in np.flatnonzero(mask)])
    local.q = net.q[mask]
    local.weak = net.weak[mask]
    local.S = net.S[:, mask]
    local.R = net.R[:, mask]
    local.Jmask = ((local.S != 0) @ (local.R.T != 0)) | np.eye(net.n, dtype=bool)
    return local


def compile_library(net, folder, compat=None, source=GPU):
    folder = folder.resolve()
    folder.mkdir(parents=True, exist_ok=True)
    d, p, c, _, sh = tables(net)
    p.tofile(folder / "plan.bin")
    c[10] = 0.0
    with (folder / "plan.h").open("w") as f:
        for k, v in dict(d, SHMEM=sh, PLAN_BYTES=p.nbytes).items():
            print(f"constexpr int {k}={v};", file=f)
        print("static double constants[] = {" + ",".join(str(float(x)) for x in c) + "};", file=f)
    sp.run(["ld", "-r", "-b", "binary", "plan.bin", "-o", "plan.o"], cwd=folder, check=True)
    cuda = Path(os.environ["CUDA_HOME"])
    lib = cuda / "lib64" if (cuda / "lib64").is_dir() else cuda / "lib"
    flags = shlex.split(os.getenv("CUDA_NVCC_FLAGS", ""))
    if compat:
        flags.append("-I" + str(compat.resolve()))
    sp.run(
        [
            str(cuda / "bin/nvcc"),
            "-std=c++17",
            "-O3",
            "-arch=" + os.getenv("GPU_ARCH", "native"),
            "--fmad=false",
            "-Xcompiler=-fPIC",
            *flags,
            "-I.",
            "-I" + str(cuda / "include"),
            "-I" + str(source),
            "-c",
            str(source / "runtime.cu"),
            "-o",
            "runtime.o",
        ],
        cwd=folder,
        check=True,
    )
    sp.run(
        [
            "g++",
            "-shared",
            "-Wl,-Bsymbolic",
            "-Wl,-z,noexecstack",
            "runtime.o",
            "plan.o",
            "-L" + str(lib),
            "-Wl,-rpath," + str(lib),
            os.getenv("CUDA_RUNTIME", "-lcudart"),
            "-o",
            "run.so",
        ],
        cwd=folder,
        check=True,
    )
    print(folder.name, net.m, d["NNZ"], d["NLU"], sh, flush=True)


class Device:
    def __init__(self, net, mask, folder):
        self.lib = ct.CDLL(str((folder / "run.so").resolve()))
        self.meta = net
        self.keep = np.flatnonzero(np.r_[np.ones(3 + net.n, bool), mask, np.ones(10 * net.w, bool)])
        self.lib.stellar_gpu_init.argtypes = [ct.c_int, ct.c_double, ct.c_double, ct.c_double]
        self.lib.stellar_gpu_run.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_int, ct.c_void_p]

    def advance(self, p, dt, limit):
        n = len(p)
        net = self.meta
        out = np.zeros((n, 10 + net.n))
        if n == 0:
            return out, 0.0
        count = self.lib.stellar_gpu_init(n, *net.const[8:10], dt)
        if count < 1:
            raise RuntimeError("Device setup failed")
        data = np.ascontiguousarray(p[:, self.keep])
        wall = ct.c_double(0.0)
        code = self.lib.stellar_gpu_run(n, data.ctypes.data, out.ctypes.data, limit, ct.byref(wall))
        if code != 0:
            raise RuntimeError(code)
        return out, wall.value


def trial(net, folders, plans, variants, repeat):
    from packets import read

    rows = []
    eps, scale = net.const[8:10]
    for case, folder in folders.items():
        for k, (n, m, w, limit, dt, p, captured) in enumerate(read(folder / "device.packets")):
            if case == "silicon" and k == 0:
                continue  # used for creating masks
            if (n, m, w) != (net.n, net.m, net.w):
                raise ValueError("Network mismatch")
            x0 = p[:, 3 : n + 3]
            b = flux_budget(net, p, x0, dt)
            selected = np.full(len(p), 2, dtype=int)
            for j in [1, 0]:
                selected[b[:, ~plans[j]].sum(axis=1) <= eps * scale] = j
            # Both in the same context, including first full-batch warmup.
            full_time = []
            local_time = []
            retry_time = []
            for step in range(repeat + 1):
                partial = np.empty_like(captured)
                split = 0.0
                for order in ["full", "local"] if step % 2 else ["local", "full"]:
                    if order == "full":
                        full, baseline = variants[2].advance(p, dt, limit)
                        continue
                    for j in range(3):
                        idx = selected == j
                        partial[idx], elapsed = variants[j].advance(p[idx], dt, limit)
                        split += elapsed
                if step == 0:
                    if not np.array_equal(full[:, 0], captured[:, 0]):
                        raise ArithmeticError("Full replay status changed")
                    ok = full[:, 0] == 0
                    if not np.allclose(full[ok, 10:], captured[ok, 10:], atol=1e-12, rtol=1e-10):
                        raise ArithmeticError("Full replay changed composition")
                    # Retain the original failure path and reject any budget
                    # violations in the changed plan. An oracle is used below
                    # only for reporting errors, never to choose the plan.
                    reject = (partial[:, 0] != 0) & (selected != 2)
                    for j in [0, 1]:
                        idx = np.flatnonzero((selected == j) & ~reject)
                        if not len(idx):
                            continue
                        xe = partial[idx, 10:]
                        unsafe = (np.min(xe, axis=1) < 0) | (abs((xe - x0[idx]).sum(1)) > eps * scale)
                        unsafe |= ~np.isfinite(xe).all(1)
                        reject[idx[unsafe]] = True
                        idx = idx[~unsafe]
                        end = flux_budget(net, p[idx], partial[idx, 10:], dt)
                        reject[idx[end[:, ~plans[j]].sum(axis=1) > eps * scale]] = True
                replacement, retry = variants[2].advance(p[reject], dt, limit)
                partial[reject] = replacement
                if step > 0:
                    full_time.append(baseline)
                    local_time.append(split)
                    retry_time.append(retry)
            common = (full[:, 0] == 0) & (partial[:, 0] == 0)
            dx = partial[common, 10:] - full[common, 10:]
            base = (full[common, 10:] - x0[common]) @ net.energy / dt - full[common, 8]
            heat = dx @ net.energy / dt - (partial[common, 8] - full[common, 8])
            abundance_error = abs(dx) / np.maximum(x0[common], net.mass * scale)
            row = dict(
                case=case,
                net=n,
                batch=k,
                dt=dt,
                count=len(p),
                smaller=int(sum(selected == 0)),
                larger=int(sum(selected == 1)),
                full=int(sum(selected == 2)),
                retried=int(sum(reject)),
                changed_success=int(sum((partial[:, 0] == 0) != (full[:, 0] == 0))),
                matched=int(sum(common)),
                max_dx=abs(dx).max(),
                max_dye=abs(dx @ net.protons).max(),
                over_budget=int(np.sum(abundance_error.max(axis=1) > eps)),
                heating_l1=abs(heat).sum() / abs(base).sum(),
                max_loss_diff=abs(partial[common, 8] - full[common, 8]).max(),
                baseline_s=np.median(full_time),
                subsets_s=np.median(local_time),
                redo_s=np.median(retry_time),
                total_s=np.median(np.add(local_time, retry_time)),
            )
            print(
                case,
                n,
                k,
                row["smaller"],
                row["larger"],
                row["full"],
                row["retried"],
                row["over_budget"],
                round(row["baseline_s"] / row["total_s"], 3),
                flush=True,
            )
            rows.append(row)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--dataset", action="append", nargs=3, required=True, metavar=("DESCRIPTOR", "SILICON", "IRON")
    )
    p.add_argument("--build", action="store_true")
    p.add_argument("--compat", type=Path, help="Optional include directory for CUDA header compatibility")
    p.add_argument("--repeat", type=int, default=3)
    args = p.parse_args()
    rows = []
    for desc, silicon, iron in args.dataset:
        net = load(desc)
        dirs = [Path(f"local-{net.n}-{i}") for i in range(3)]
        plans = masks(net, silicon)
        if args.build:
            for folder, mask in zip(dirs, plans):
                np.save(folder.with_suffix(".npy"), mask)
                compile_library(subset(net, mask), folder, args.compat)
        else:
            for folder, mask in zip(dirs, plans):
                np.testing.assert_array_equal(np.load(folder.with_suffix(".npy")), mask)
            variants = [Device(net, mask, folder) for mask, folder in zip(plans, dirs)]
            rows.extend(
                trial(net, dict(silicon=Path(silicon), iron=Path(iron)), plans, variants, args.repeat)
            )
            write(args.output, rows)


if __name__ == "__main__":
    main()
