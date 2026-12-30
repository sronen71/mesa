#!/usr/bin/env bash
set -euo pipefail
: "${MESA_DIR:?Set MESA_DIR to the built tree}"
here=$(cd "$(dirname "$0")" && pwd)
a=$(cd "$here/../.." && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
shift
obj=$(mktemp -d "$out/gear.XXXXXXXX")
cd "$obj"
python3 "$a/instrument.py"
python3 "$here/instrument.py"
includes=()
for dir in "$MESA_DIR"/{star/{private,public,defaults,job},net/{private,public},mtx/public,build/*/{modules,include}}; do
    if [[ -d $dir ]]; then includes+=("-I$dir"); fi
done
cc -std=c11 -O2 -Wall -Wextra -fPIC ${SUN_CFLAGS:-} -c "$here/driver.c"
gfortran -O2 -cpp -ffree-line-length-none -ffp-contract=off -fopenmp -fno-sign-zero \
    -ftrampoline-impl=heap -fPIC "${includes[@]}" -c gear_burn.f90 gear_replay.f90 \
    "$a/stellar_retry_test.f90" mon.f90 dump.f90 front_mesh.f90
libs="-lsundials_cvode -lsundials_nvecserial -lsundials_sunmatrixdense -lsundials_sunlinsoldense -lsundials_core"
cc -std=c11 -O2 -Wall -Wextra "$here/check.c" driver.o -o check ${SUN_LIBS:-$libs} ${BLAS_LIBS:--llapack -lblas} -lm
OPENBLAS_NUM_THREADS=1 ./check
for case in 20M_pre_ms_to_core_collapse:star20 split_burn_big_net:star25; do
    make -s -C "$MESA_DIR/star/test_suite/${case%:*}" -f Makefile -f - probe \
        OUT="$out/${case#*:}" OBJ="$obj" SUN="${SUN_LIBS:-$libs}" "$@" <<'MAKE'
.PHONY: probe
probe: $(OBJS) $(ALL_DEPS)
	$(EXECUTABLE) -o $(OUT) $(OBJ)/*.o $(OBJS) $(LIB_DEP_ARGS) $(SUN)
MAKE
done
