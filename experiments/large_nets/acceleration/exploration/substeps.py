"""Trace accepted, extrapolated CUDA substeps on an isolated replay build.

Replay checks do not change the integrated system. The uninstrumented
trajectory supplies the expected number of substeps and final composition.
"""

import argparse
import ctypes as ct
from pathlib import Path
import shutil
import numpy as np

from gpu_variant import replace
from local import Device, GPU, compile_library
from packets import load, read


def build_trace(net, folder, compat):
    src = folder.resolve() / "source"
    src.mkdir(parents=True, exist_ok=True)
    for name in ("runtime.cu", "zone.cuh"):
        shutil.copy(GPU / name, src / name)
    replace(
        src / "zone.cuh",
        "struct System {",
        """__device__ double *trace_ptr;
__device__ int trace_capacity;
struct System {""",
    )
    replace(
        src / "zone.cuh",
        "                        x += h;",
        """                        x += h;
                        if (num<=trace_capacity) {
                            double *it=trace_ptr+((size_t)blockIdx.x*trace_capacity+num-1)*(N+3);
                            if (!t) {
                                it[0]=h;
                                it[1]=evals;
                                it[2]=factors;
                            }
                            if (t<N) it[3+t]=state*mass;
                        }""",
    )
    with (src / "runtime.cu").open("a") as f:
        f.write("""
namespace {
double *trace_target = nullptr;
}
extern "C" int trace_begin(int count,int capacity) {
    if (trace_target) return -1;
    size_t bytes=(size_t)count*capacity*(N+3)*sizeof(double);
    CHECK_CUDA(cudaMalloc(&trace_target,bytes));
    CHECK_CUDA(cudaMemset(trace_target,0,bytes));
    CHECK_CUDA(cudaMemcpyToSymbol(trace_ptr,&trace_target,sizeof(trace_target)));
    CHECK_CUDA(cudaMemcpyToSymbol(trace_capacity,&capacity,sizeof(capacity)));
    return 0;
}
extern "C" int trace_end(int count,int capacity,double *out) {
    size_t bytes=(size_t)count*capacity*(N+3)*sizeof(double);
    CHECK_CUDA(cudaMemcpy(out,trace_target,bytes,cudaMemcpyDeviceToHost));
    CHECK_CUDA(cudaFree(trace_target));
    trace_target=nullptr;
    return 0;
}
""")
    compile_library(net, folder, compat, src)


def trace(net, folder, device, outfile):
    n, m, w, limit, dt, p, ref = next(read(folder / "device.packets"))
    if (n, m, w) != (net.n, net.m, net.w):
        raise ValueError("Wrong network")
    idx = np.flatnonzero(ref[:, 0] == 0)
    cap = int(ref[idx, 1].max())
    if cap > limit or cap < 1:
        raise ValueError("Incorrect trace length")
    data = np.zeros((len(idx), cap, n + 3))
    if device.lib.trace_begin(len(idx), cap):
        raise RuntimeError("Trace allocation failed")
    outputs, _ = device.advance(p[idx], dt, limit)
    if device.lib.trace_end(len(idx), cap, ct.c_void_p(data.ctypes.data)):
        raise RuntimeError("Trace readback failed")
    np.testing.assert_array_equal(outputs[:, 0:5], ref[idx, 0:5])
    np.testing.assert_allclose(outputs[:, 10:], ref[idx, 10:], atol=1e-13, rtol=1e-10)
    steps = outputs[:, 1].astype(int)
    np.testing.assert_allclose(data[:, :, 0].sum(1), dt, rtol=1e-12)
    np.testing.assert_array_equal(data[np.arange(len(idx)), steps - 1, 3:], outputs[:, 10:])
    np.savez(outfile, p=p[idx], states=data, steps=steps, dt=dt, original_idx=idx)
    print(folder, len(idx), len(p), cap, sum(steps), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("descriptor", type=Path)
    ap.add_argument("folders", nargs="*", type=Path)
    ap.add_argument("--compat", type=Path)
    ap.add_argument("--build", action="store_true")
    args = ap.parse_args()
    net = load(args.descriptor)
    out = Path(f"trace-{net.n}")
    if args.build:
        build_trace(net, out, args.compat)
    else:
        device = Device(net, np.ones(net.m, bool), out)
        for folder in args.folders:
            trace(net, folder, device, folder / "substeps.npz")
