#!/usr/bin/env bash
# Isolated ROS2 probe. Reuse the fixed-grid differential terms of the BDF test.
set -euo pipefail
: "${MESA_DIR:?Set MESA_DIR to a built MESA tree}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
obj=$(mktemp -d "$out/ros.XXXXXXXX")
cd "$obj"
python3 "$here/../instrument.py"
for unit in evolve hydro_chem_eqns hydro_energy hydro_momentum struct_burn_mix; do
    cp "$MESA_DIR/star/private/$unit.f90" .
done
patch --batch --fuzz=0 -p1 < "$here/../time/equations.diff"
# Only the three differential equation files are used from this patch.
python3 - "$here" <<'PY'
import sys
from pathlib import Path
f = Path("dump.f90")
s = f.read_text()
anchor = "            call do_equations(ierr)"
i = s.index(anchor, s.index("call set_xscale_info("))
s = s[:i] + (Path(sys.argv[1]) / "ros.inc").read_text() + s[i:]
f.write_text(s)
PY
includes=()
for dir in "$MESA_DIR"/{star/{private,public,defaults,job},net/{private,public},mtx/public,build/*/{modules,include}}; do
    if [[ -d $dir ]]; then includes+=("-I$dir"); fi
done
gfortran -O2 -cpp -ffree-line-length-none -ffp-contract=off -fopenmp -fno-sign-zero \
  -ftrampoline-impl=heap -fPIC "${includes[@]}" -c "$here/../time/stellar_bdf_test.f90" \
  hydro_{chem_eqns,energy,momentum}.f90 "$here/../stellar_retry_test.f90" \
  mon.f90 dump.f90 front_mesh.f90 "$here/../replay_zones.f90"
for case in 20M_pre_ms_to_core_collapse:star20 split_burn_big_net:star25; do
    make -s -C "$MESA_DIR/star/test_suite/${case%:*}" -f Makefile -f - probe OUT="$out/${case#*:}" OBJ="$obj" "${@:2}" <<'MAKE'
.PHONY: probe
probe: $(OBJS) $(ALL_DEPS)
	$(EXECUTABLE) -o $(OUT) $(OBJ)/*.o $(OBJS) $(LIB_DEP_ARGS)
MAKE
done
