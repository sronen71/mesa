"""Isolate the cool-cell test from the normal stellar library and CUDA kernels."""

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
    net = folder / "gpu/net.f90"
    shutil.copyfile(Path(os.environ["MESA_DIR"]) / "star/private/net.f90", net)
    replace(
        net,
        "      contains\n\n      logical function can_reuse_split_rates(s)",
        (here / "cool.inc").read_text().rstrip(),
    )
    call = "         check_op_split_burn = s% op_split_burn"
    replace(net, call, call + "\n         call start_cool(s,nzlo,nzhi)")
    loop = "!$OMP END PARALLEL DO\n            if (.not. okay) ierr = -1"
    replace(
        net,
        loop,
        loop
        + """
            if (cool_enabled) write(*,'(a,7(1x,i0))') 'COOL',s%model_number,s%solver_iter,s%nz, &
               count(cool_code==0),count(cool_code==1),count(cool_code==2),count(cool_code==3)
            cool_enabled=.false.""",
    )
    replace(net, "         logical :: clipped_T", "         logical :: clipped_T, would_skip")
    start = "         log10_rho = s% lnd(k)/ln10"
    replace(
        net,
        start,
        """         would_skip=.false.
         if (cool_enabled) then
            would_skip = inert(s,k)
            if (would_skip .and. .not. checking) then
               ! The regular initialization above zeros the sources and
               ! all partials. Also clear the outputs for individual rates.
               cool_code(k)=2
               ! A mesh can depend on a log gradient even for trace
               ! burning. Hold sources constant in this variant.
               if (allocated(held)) then
                  s%eps_nuc(k)=held(1,k)
                  s%eps_nuc_neu_total(k)=held(2,k)
                  s%dxdt_nuc(:,k)=held(3:2+s%species,k)
                  s%eps_nuc_categories(:,k)=held(3+s%species:,k)
               end if
               s%raw_rate(:num_reactions,k)=0d0
               s%screened_rate(:num_reactions,k)=0d0
               s%eps_nuc_rate(:num_reactions,k)=0d0
               s%eps_neu_rate(:num_reactions,k)=0d0
               return
            end if
         end if
"""
        + start,
    )
    save = "         if (.false.) call show_stuff(s,k)\n\n      end subroutine do1_net"
    replace(net, save, "         if (cool_enabled) call observe_cool(s,k,would_skip)\n" + save)
    build = folder / "gpu/build.sh"
    replace(build, '-c "$gpu/stellar_gpu.f90"', '-c "$gpu/net.f90" "$gpu/stellar_gpu.f90"')
    replace(build, 'driver+=("$build/stellar_gpu.o"', 'driver+=("$build/net.o" "$build/stellar_gpu.o"')


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    stage(ap.parse_args().folder)
