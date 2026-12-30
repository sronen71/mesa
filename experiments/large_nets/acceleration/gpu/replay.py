"""Time captured MESA burn kernels with the same floating-point precision.

No integration happens here. Both devices see the original trial matrices
and rate data. Batch construction, file I/O and JIT compilation are excluded.
"""

import argparse
import ctypes as ct
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np


def pinned(shape):
    count = int(np.prod(shape))
    return np.frombuffer(cp.cuda.alloc_pinned_memory(count * 8), dtype="f8", count=count).reshape(shape)


def elapsed(fn, repeats, on_device=False):
    def run():
        fn()
        if on_device:
            cp.cuda.get_current_stream().synchronize()

    run()
    times = []
    for _ in range(repeats):
        start = perf_counter()
        run()
        times.append(perf_counter() - start)
    return median(times)


def shifted(folder, n, args):
    record = np.dtype([("order", "i4"), ("steps", "i4"), ("inputs", "f8", 1+n*n+n), ("x", "f8", n)])
    raw = np.memmap(folder / "shifts.bin", mode="r", offset=8, dtype=record)
    totals = np.zeros(3)
    error = 0.0
    # One independent first solve per cell on each trial. Fewer survive
    # to later rounds. Adaptive ranks do not have a common physical time.
    for rank in np.unique(raw["order"]):
        mask = raw["order"] == rank
        count = int(mask.sum())
        inputs = pinned((count, 1+n*n+n))
        inputs[:] = raw["inputs"][mask]
        out = pinned((count, n))
        expected = raw["x"][mask]
        def host():
            if cpu.shifts(count,n,inputs.ctypes.data,out.ctypes.data):
                raise ArithmeticError("Singular CPU factor")
        totals[0] += elapsed(host,args.repeat)
        np.testing.assert_array_equal(out,expected)
        if args.cpu_only:
            continue
        src = cp.asarray(inputs)
        mat = cp.empty((count,n,n),dtype="f8")
        y = cp.empty((count,n),dtype="f8")
        piv = cp.empty((count,n),dtype="i4")
        info = cp.empty(count,dtype="i4")
        result = np.zeros(1,dtype="i4")
        handle = cp.cuda.device.get_cublas_handle()
        ptr_a = cp.arange(count,dtype=cp.uintp)*mat.strides[0]+mat.data.ptr
        ptr_b = cp.arange(count,dtype=cp.uintp)*y.strides[0]+y.data.ptr

        def solve():
            form((count,),(256,),(np.int32(n),src,mat,y))
            blas.dgetrfBatched(handle, n, ptr_a.data.ptr, n, piv.data.ptr, info.data.ptr, count)
            blas.dgetrsBatched(handle,blas.CUBLAS_OP_N,n,1,ptr_a.data.ptr,n,piv.data.ptr,
                               ptr_b.data.ptr,n,result.ctypes.data,count)

        def transfer():
            src.set(inputs)
            solve()
            y.get(out=out,blocking=False)
        totals[1] += elapsed(solve,args.repeat,True)
        totals[2] += elapsed(transfer,args.repeat,True)
        if result[0] or cp.any(info) or not np.isfinite(out).all():
            raise ArithmeticError("Failed CUDA solve")
        # The file and the cuBLAS matrices are in column-major order.
        a = cp.eye(n)-src[:,0,None,None]*src[:,1:-n].reshape(count,n,n).transpose(0,2,1)
        b = src[:,-n:,None]
        r = cp.max(cp.abs(a@y[...,None]-b),axis=(1,2))
        scale = cp.max(cp.abs(a)@cp.abs(y[...,None])+cp.abs(b),axis=(1,2))
        ratio = cp.max(r / cp.maximum(scale,np.finfo(float).tiny)).item()
        if not ratio <= 128*n*np.finfo(float).eps:
            raise ArithmeticError("Failed backward error test")
        error=max(error,ratio)
    return stats("first_solve",len(raw),int(raw["order"].max()),totals,error)


def stats(name, cases, batches, totals, error):
    return dict(kernel=name, count=cases, batches=batches, cpu_s=totals[0],
                device_s=totals[1] or None, roundtrip_s=totals[2] or None, max_error=error)


def paired(folder,n,batch,args):
    f=folder/"pairs.bin"
    size,m=map(int,np.fromfile(f,dtype="i4",count=2))
    if size!=n or m<=0: raise ValueError("Bad reaction dimensions")
    ids=np.fromfile(f,dtype="i4",offset=8,count=4*m).reshape(m,4)-1
    if np.any(ids[:,:3]<0) or np.any(ids>=n) or np.any(ids[:,3]<-1): raise ValueError("Bad isotope")
    raw = np.memmap(f,mode="r",offset=8+16*m,dtype="f8").reshape(-1,4*n+2*m)
    if not args.cpu_only:
        # Gather each isotope's incidences in MESA order to reproduce
        # both the compensated sum and the bound on its roundoff.
        groups = [[] for _ in range(n)]
        for i,indices in enumerate(ids):
            for k,j in enumerate(indices):
                if j>=0: groups[j].append((1 if k>=2 else -1)*(i+1))
        ids_gpu=cp.asarray(ids)
        ptr=cp.asarray([0]+list(np.cumsum([len(row) for row in groups])),dtype="i4")
        edges=cp.asarray([v for row in groups for v in row],dtype="i4")
    totals=np.zeros(3)
    batches=0
    for start in range(0,len(raw),batch):
        batches+=1
        rows=raw[start:start+batch]
        count=len(rows)
        inputs=pinned((count,n+2*m))
        inputs[:]=rows[:,:n+2*m]
        out=pinned((count,3*n))
        expected=rows[:,n+2*m:]
        def host():
            cpu.scatter(count,n,m,ids.ctypes.data,inputs.ctypes.data,out.ctypes.data)
        totals[0]+=elapsed(host,args.repeat)
        np.testing.assert_array_equal(out,expected)
        if args.cpu_only:
            continue
        src=cp.asarray(inputs)
        dst=cp.empty_like(out)
        def run():
            gather((count,),(256,),(np.int32(n),np.int32(m),ids_gpu,ptr,edges,src,dst),
                   shared_mem=24*m)
        def transfer():
            src.set(inputs)
            run()
            dst.get(out=out,blocking=False)
        totals[1]+=elapsed(run,args.repeat,True)
        totals[2]+=elapsed(transfer,args.repeat,True)
        np.testing.assert_array_equal(out,expected)
    return stats("reversible_pairs",len(raw),batches,totals,0.0)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path,nargs="+")
    p.add_argument("--repeat",type=int,default=5)
    p.add_argument("--cpu-only",action="store_true")
    p.add_argument("--kernel",choices=("both","pairs","shifts"),default="both")
    p.add_argument("--lib",type=Path,default=Path("cpu_kernels.so"))
    args=p.parse_args()
    cpu=ct.CDLL(str(args.lib.resolve()))
    cpu.shifts.argtypes=[ct.c_int]*2+[ct.c_void_p]*2
    cpu.scatter.argtypes=[ct.c_int]*3+[ct.c_void_p]*3
    cpu.scatter.restype=None
    name=None
    if not args.cpu_only:
        import cupy as cp
        from cupy_backends.cuda.libs import cublas as blas
        name=cp.cuda.runtime.getDeviceProperties(0)["name"].decode()
        source=Path(__file__).with_name("pairs.cu").read_text()
        opts=("--std=c++17","--fmad=false")
        gather=cp.RawKernel(source,"gather",options=opts)
        form=cp.RawKernel(source,"form",options=opts)
    else:
        pinned=np.empty
    for path in args.folder:
        n=int(np.fromfile(path/"shifts.bin",dtype="i4",count=1)[0])
        zones=len((path/"burns.data").read_text().splitlines())
        meta=json.loads((path/"run.json").read_text())
        if n!=meta["net"] or len((path/"zones.in").read_text().splitlines())!=1:
            raise ValueError("Use a single all-zone burn per folder")
        def emit(data):
            data.update(model=meta["model_sha256"],zone_count=zones,species=n,gpu=name,repeats=args.repeat)
            print(json.dumps(data),flush=True)
        if args.kernel!="shifts":emit(paired(path,n,zones,args))
        if args.kernel!="pairs":emit(shifted(path,n,args))
