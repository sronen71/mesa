"""Install spatial and temporal defect estimators in a private benchmark build."""

import argparse
import os
from pathlib import Path
import shutil

from gpu_variant import replace


def stage(folder):
    here = Path(__file__).resolve().parent
    shutil.copytree(
        here.parent, folder, ignore=shutil.ignore_patterns("results", "exploration", "__pycache__")
    )
    decl = "real(dp), allocatable :: source_inner(:), source_outer(:)"
    replace(
        folder / "instrument.py",
        decl,
        decl
        + """
      real(dp), allocatable :: resolution(:), prev_rates(:,:), prev_mass(:), pre_burn(:,:)
      real(dp) :: prev_dt = 0d0""",
    )
    hook = "if (s%use_other_mesh_delta_coeff_factor) s%other_mesh_delta_coeff_factor => refine_front"
    replace(
        folder / "instrument.py",
        hook,
        """if (s%use_other_mesh_delta_coeff_factor) then
            s%other_mesh_delta_coeff_factor => refine_front
            if (s%use_other_before_struct_burn_mix) error stop 'existing before-burn hook'
            s%other_before_struct_burn_mix => store_state
         end if""",
    )
    # An arbitrary user hook disables MESA's early timestep rejection.
    # Our observer only copies arrays. Call it privately without setting
    # the controls for general hooks, so the solver uses identical checks.
    source = Path(os.environ["MESA_DIR"]) / "star/private/struct_burn_mix.f90"
    private = folder / "gpu/struct_burn_mix.f90"
    shutil.copyfile(source, private)
    replace(
        private,
        "if (s% use_other_before_struct_burn_mix) then",
        "if (s% use_other_mesh_delta_coeff_factor .or. s% use_other_before_struct_burn_mix) then",
    )
    replace(
        folder / "gpu/build.sh", '"$MESA_DIR/star/private/struct_burn_mix.f90"', '"$gpu/struct_burn_mix.f90"'
    )
    front = folder / "front.inc"
    header = front.read_text().split("      ! Burn diagnostics")[0]
    front.write_text(header + (here / "adaptive.inc").read_text())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    stage(ap.parse_args().folder)
