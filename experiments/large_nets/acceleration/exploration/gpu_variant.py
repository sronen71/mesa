"""Generate isolated copies for CPU and GPU experiments, never edit the production kernel."""

import argparse
from pathlib import Path
import shutil


def replace(file, old, new):
    text = file.read_text()
    if text.count(old) != 1:
        raise ValueError(f"{file.name}: expected one {old}")
    file.write_text(text.replace(old, new))


def shifts(gpu):
    # Rebuild the CPU one-zone driver with the shifted-system recorder.
    # Leave the independent rate-pair recorder unlinked to save disk space.
    marker = '    driver+=("$build/replay_zones.o")'
    replace(
        gpu.parent / "build.sh",
        marker,
        marker
        + """
    python3 -B "$here/gpu/capture.py"
    "${fc[@]}" -c trace_shifts.f90
""",
    )
    for suite, name in (("20M_pre_ms_to_core_collapse", "star20"), ("split_burn_big_net", "star25")):
        old = f'link {suite} {name} "" "$@"'
        replace(gpu.parent / "build.sh", old, old.replace('""', '"$build/trace_shifts.o"'))


def capture(gpu):
    # Save complete individual zone integrations at the CPU/GPU boundary.
    # I/O occurs outside of the kernel timer. Never use this build for timing.
    file = gpu / "runtime.cu"
    replace(
        file,
        "    *seconds = ms * 1.e-3;",
        """    *seconds = ms * 1.e-3;
    if (auto fp = std::fopen("device.packets","ab")) {
        int meta[] = {N,M,NW,zones,limit};
        std::fwrite(meta,sizeof(int),5,fp);
        std::fwrite(constants+10,sizeof(double),1,fp);
        std::fwrite(host_in,input_size,zones,fp);
        std::fwrite(host_out,output_size,zones,fp);
        std::fclose(fp);
    }""",
    )


def mixed(gpu):
    # FP32 factorization only. Triangular accumulation, rates, defects and
    # time integration stay FP64. Keep the original backward-error bound.
    file = gpu / "zone.cuh"
    replace(file, "All evolution is FP64.", "Experimental FP32 factors with FP64 refinement.")
    replace(file, "double *lu, *flux,", "float *lu;\n    double *flux,")
    replace(file, "lu(sm), flux(lu + NLU)", "lu(reinterpret_cast<float*>(sm)), flux(sm + (NLU+1)/2)")
    replace(file, "double a = lu[lo(item)]", "float a = lu[lo(item)]")
    replace(file, "a = fma(-lu[lo(q)], lu[hi(q)], a);", "a = fmaf(-lu[lo(q)], lu[hi(q)], a);")
    replace(file, "lu[t] = 1. / lu[t];", "lu[t] = 1.f / lu[t];")
    replace(file, "s = fma(lu[lo(el)], v[hi(el)], s);", "s = fma(double(lu[lo(el)]), v[hi(el)], s);")
    replace(
        file,
        "if (error > bound) {",
        """for (int k = 0; k < 3 && error > bound; ++k) {
            double previous = error;""",
    )
    replace(
        file,
        "            error = residual(h, b, sol, r);",
        """            error = residual(h, b, sol, r);
            if (error >= previous) break;""",
    )
    replace(gpu / "plan.py", "8 * (len(slots) + 2 * len(pairs)", "8 * ((len(slots)+1)//2 + 2 * len(pairs)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("variant", choices=("capture", "mixed", "shifts"))
    a = ap.parse_args()
    src = Path(__file__).resolve().parents[1]
    shutil.copytree(src, a.folder, ignore=shutil.ignore_patterns("results", "exploration", "__pycache__"))
    {"capture": capture, "mixed": mixed, "shifts": shifts}[a.variant](a.folder / "gpu")
