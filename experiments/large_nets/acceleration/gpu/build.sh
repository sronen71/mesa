# Sourced by ../build.sh inside its private object directory.
# Only the optional research binaries link CUDA. MESA's library is unchanged.
: "${CUDA_HOME:?Set CUDA_HOME to the CUDA toolkit root}"
if [[ ! -e verify_rhs.f90 || -e time_loop.f90 ]]; then
    echo 'GPU_PLAN requires the candidate tree and TIME_METHODS disabled' >&2
    exit 1
fi
gpu="$here/gpu"
python3 -B "$gpu/plan.py" "$GPU_PLAN" .
ld -r -b binary plan.bin -o plan.o
defines=(-DMESA_GPU_BURN)
if [[ ${GPU_TRACE:-0} == 1 ]]; then defines+=(-DMESA_GPU_TRACE); fi
read -ra nvcc_flags <<< "${CUDA_NVCC_FLAGS:-}"
# CUDA 13.0's declarations conflict with new glibc headers on some Linux
# distributions. Opt in only on affected hosts. Never edit the installed SDK.
if [[ ${CUDA_RSQRT_COMPAT:-0} == 1 ]]; then
    mkdir -p compat
    cp -R "$CUDA_HOME/include/." compat/
    sed -i -E '/^extern .*__device_builtin__ .* rsqrt(f)?\((double|float) x\);$/s/;$/ noexcept;/' compat/crt/math_functions.h
    nvcc_flags+=("-I$build/compat")
fi
"$CUDA_HOME/bin/nvcc" -std=c++17 -O3 -arch="${GPU_ARCH:-native}" --fmad=false -Xcompiler=-fPIC \
    "${nvcc_flags[@]}" "${defines[@]}" -I. -I"$CUDA_HOME/include" -I"$gpu" -c "$gpu/runtime.cu"
"${fc[@]}" -I. -I"$gpu" "${defines[@]}" -c "$gpu/stellar_gpu.f90" "$MESA_DIR/star/private/struct_burn_mix.f90"
driver+=("$build/stellar_gpu.o" "$build/struct_burn_mix.o" "$build/plan.o" "$build/runtime.o")
libdir=${CUDA_LIBDIR:-$CUDA_HOME/lib64}
if [[ ! -d $libdir ]]; then libdir="$CUDA_HOME/lib"; fi
runtime=${CUDA_RUNTIME:--lcudart}
gpu_ldflags="-Wl,-z,noexecstack -L$libdir -Wl,-rpath,$libdir $runtime -lstdc++"
cp "$GPU_PLAN/reactions.txt" "$out/reactions.txt"
