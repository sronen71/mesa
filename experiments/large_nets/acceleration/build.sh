#!/usr/bin/env bash
# Compile the same driver against an already built MESA tree. The tree can be
# the reference version or the version with the experimental solver.
set -euo pipefail
: "${MESA_DIR:?Set MESA_DIR to the built tree}"
if [[ -n ${GPU_PLAN:-} ]]; then GPU_PLAN=$(cd "$GPU_PLAN" && pwd); fi
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
shift
cd "$out"
build=$(mktemp -d "$out/objects.XXXXXXXX")
cd "$build"
python3 "$here/instrument.py"
includes=()
for dir in "$MESA_DIR"/{star/{private,public,defaults,job},net/{private,public},mtx/public,build/*/{modules,include}}; do
    if [[ -d $dir ]]; then includes+=("-I$dir"); fi
done
fc=(gfortran -O2 -cpp -ffree-line-length-none -ffp-contract=off -fopenmp -fno-sign-zero
    -ftrampoline-impl=heap -fPIC "${includes[@]}")
check=(-fcheck=all -ffpe-trap=invalid,zero,overflow -finit-real=snan)
# Use e.g. BLAS_LIBS="-L/path/to/openblas -lopenblas" for a local install.
read -ra blas <<< "${BLAS_LIBS:--llapack -lblas}"
if grep -q solver_inexact_chemistry "$MESA_DIR/star/defaults/controls_dev.defaults"; then
    touch "$out/inexact-chemistry"
fi
if grep -q op_split_burn_precheck "$MESA_DIR/star/defaults/controls_dev.defaults"; then
    touch "$out/split-precheck"
fi
if grep -q solver_mlt_predictor "$MESA_DIR/star/defaults/controls_dev.defaults"; then
    touch "$out/mlt-predictor"
fi
driver=("$build/mon.o" "$build/dump.o" "$build/front_mesh.o")
if [[ -f verify_rhs.f90 ]]; then
    "${fc[@]}" -c "$here/stellar_retry_test.f90"
    driver+=("$build/stellar_retry_test.o")
    touch "$out/transfer-and-retry"
fi
"${fc[@]}" -c mon.f90 dump.f90 front_mesh.f90
gpu_ldflags=
if [[ -n ${GPU_PLAN:-} ]]; then
    source "$here/gpu/build.sh"
elif ! grep -q 'time0, timing_before' "$MESA_DIR/star/private/struct_burn_mix.f90"; then
    mkdir -p star/private
    cp "$MESA_DIR/star/private/struct_burn_mix.f90" star/private/
    patch -p1 < "$here/../timing.diff"
    "${fc[@]}" -c star/private/struct_burn_mix.f90
    driver+=("$build/struct_burn_mix.o")
fi
if [[ -f verify_rhs.f90 ]]; then
    "${fc[@]}" -c "$here/replay_zones.f90"
    driver+=("$build/replay_zones.o")
fi

link() {
    local case_dir=$1 name=$2 extra=$3
    shift 3
    make -s -C "$MESA_DIR/star/test_suite/$case_dir" -f Makefile -f - compare_bins \
      OUT="$out/$name" OBJS_MORE="${driver[*]} $extra" GPU_LIBS="$gpu_ldflags" "$@" <<'MAKE'
.PHONY: compare_bins
compare_bins: $(OBJS) $(ALL_DEPS)
	$(EXECUTABLE) -o $(OUT) $(OBJS_MORE) $(OBJS) $(LIB_DEP_ARGS) $(GPU_LIBS)
MAKE
}

link 20M_pre_ms_to_core_collapse star20 "" "$@"
link split_burn_big_net star25 "" "$@"
if [[ -f time_loop.f90 ]]; then
    # These changes are for one fixed-grid research driver only.
    # Do not replace the production library or the regular test executables.
    (
        mkdir -p "$out/time"
        sources=(evolve hydro_chem_eqns hydro_energy hydro_momentum struct_burn_mix)
        for unit in "${sources[@]}"; do cp "$MESA_DIR/star/private/$unit.f90" .; done
        patch --batch --fuzz=0 -p1 < "$here/time/equations.diff"
        "${fc[@]}" -c "$here/time/stellar_bdf_test.f90" "${sources[@]/%/.f90}" time_loop.f90
        driver=("$build/time_loop.o" "$build/stellar_bdf_test.o" "${driver[@]:1}")
        for unit in "${sources[@]}"; do driver+=("$build/$unit.o"); done
        link 20M_pre_ms_to_core_collapse time/star20 "" "$@"
        link split_burn_big_net time/star25 "" "$@"
        touch "$out/time/time-methods"
    )
fi
if [[ ${COMPARE_BLAS_CYCLIC:-0} == 1 ]]; then
    # Reproduce the branch's earlier BLAS BCYCLIC variant using the same
    # LP64 BLAS as the new solver. This variant is for benchmarking only.
    mkdir -p star/private "$out/blas-cyclic"
    cp "$MESA_DIR/star/private/star_bcyclic.f90" star/private/
    sed 's/scipy_//g' "$here/../openblas.diff" | patch -p1
    "${fc[@]}" -c star/private/star_bcyclic.f90
    link 20M_pre_ms_to_core_collapse blas-cyclic/star20 "$build/star_bcyclic.o" "$@"
    link split_burn_big_net blas-cyclic/star25 "$build/star_bcyclic.o" "$@"
fi
if [[ ! -f verify_rhs.f90 ]]; then exit 0; fi
"${fc[@]}" -c verify_lu.f90 verify_eval.f90 verify_rhs.f90
link 20M_pre_ms_to_core_collapse audit "$build/verify_lu.o $build/verify_eval.o $build/verify_rhs.o" "$@"
groups="$MESA_DIR/star/private/star_chem_groups.f90"
solver="$MESA_DIR/star/private/star_block_solver.f90"
replay=("-L$MESA_DIR/build/star/lib" -lstar "-L$MESA_DIR/build/utils/lib" -lutils)
if [[ ${COMPARE_SPARSE:-0} == 1 ]]; then
    sparse_flags=$(pkg-config --cflags KLU UMFPACK)
    sparse_libs=$(pkg-config --libs KLU UMFPACK)
    read -ra cflags <<< "$sparse_flags"
    read -ra libs <<< "$sparse_libs"
    cc -std=c11 -O2 -Wall -Wextra "${cflags[@]}" -c "$here/sparse_replay.c"
    replay+=(-DCOMPARE_SPARSE sparse_replay.o "${libs[@]}")
fi
"${fc[@]}" "$groups" "$solver" "$here/replay_blocks.f90" "${replay[@]}" "${blas[@]}" -o "$out/matrix"
export OPENBLAS_NUM_THREADS=1
for mode in normal refine; do
    if [[ $mode == refine ]]; then
        sed 's/if (check_solution()) return/if (check_solution()) ierr = 0/' "$solver" > refine.f90
        solver=refine.f90
    fi
    "${fc[@]}" "${check[@]}" "$groups" "$solver" "$here/test_blocks.f90" "${blas[@]}" -o "test-$mode"
    for n in 1 4 20; do OMP_NUM_THREADS=$n "./test-$mode"; done
done
libs=()
for mod in net mtx math utils const; do libs+=("-L$MESA_DIR/build/$mod/lib" "-l$mod"); done
"${fc[@]}" "${check[@]}" "$MESA_DIR/net/private/net_burn_support.f90" "$here/test_burn.f90" \
    "${libs[@]}" "${blas[@]}" -o test_burn
./test_burn
"${fc[@]}" "${check[@]}" "$MESA_DIR/star/private/composition_projection.f90" "$here/test_projection.f90" -o test_projection
./test_projection
if [[ -f "$MESA_DIR/star/private/split_mixing.f90" ]]; then
    "${fc[@]}" "${check[@]}" "$MESA_DIR/star/private/split_mixing.f90" "$here/test_split_mixing.f90" -o test_split_mixing
    ./test_split_mixing
fi
if [[ -f "$MESA_DIR/star/private/solver_mlt.f90" ]]; then
    "${fc[@]}" "${check[@]}" "$MESA_DIR/star/private/solver_mlt.f90" "$here/test_solver_mlt.f90" -o test_solver_mlt
    ./test_solver_mlt
fi
"${fc[@]}" "${check[@]}" "$here/stellar_retry_test.f90" "$here/test_retries.f90" -o test_retries
./test_retries > retries.log
tail -1 retries.log
