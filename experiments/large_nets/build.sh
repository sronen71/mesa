#!/usr/bin/env bash
# Linux + gfortran. Create two executables without overwriting MESA's sources.
set -euo pipefail
: "${MESA_DIR:?Set MESA_DIR to a built MESA tree}"
: "${SCIPY_BLAS:?Set SCIPY_BLAS to the absolute path of SciPy LP64 OpenBLAS}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir "${1:?Supply a new output directory}"
out=$(cd "$1" && pwd)
cd "$out"
mkdir -p star/private
cp "$MESA_DIR"/star/private/{star_bcyclic,struct_burn_mix}.f90 star/private/
# Apply only to the copies, including when out is inside the MESA tree.
if ! grep -q "time0, timing_before" star/private/struct_burn_mix.f90; then
    patch -p1 < "$here/timing.diff"
fi
patch -p1 < "$here/openblas.diff"
grep -q "call scipy_dgemm" star/private/star_bcyclic.f90
grep -q "time0, timing_before" star/private/struct_burn_mix.f90
includes=()
for dir in "$MESA_DIR"/build/*/{modules,include}; do
    if [[ -d $dir ]]; then includes+=("-I$dir"); fi
done
flags=(-cpp -O2 -ffp-contract=off -fopenmp -ffree-line-length-none)
gfortran "${flags[@]}" "${includes[@]}" -fno-sign-zero -c star/private/struct_burn_mix.f90
gfortran "${flags[@]}" "${includes[@]}" -c star/private/star_bcyclic.f90
cd "$MESA_DIR/star/test_suite/20M_pre_ms_to_core_collapse"
make -f Makefile -f - compare_bins OUT="$out" BLAS_LIB="$SCIPY_BLAS" "${@:2}" <<'MAKE'
.PHONY: compare_bins
compare_bins: $(OBJS) $(ALL_DEPS)
	$(EXECUTABLE) -o $(OUT)/baseline $(OUT)/struct_burn_mix.o $(OBJS) $(LIB_DEP_ARGS)
	$(EXECUTABLE) -o $(OUT)/prototype $(OUT)/star_bcyclic.o $(OUT)/struct_burn_mix.o $(OBJS) $(LIB_DEP_ARGS) $(BLAS_LIB) -Wl,-rpath,$(dir $(BLAS_LIB))
MAKE
