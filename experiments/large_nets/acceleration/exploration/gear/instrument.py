"""Prepare benchmark-only, constant-state callbacks from this MESA checkout."""

import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gpu_variant import replace

a = Path(__file__).resolve().parents[2]
root = Path(os.environ["MESA_DIR"])
f = Path("gear_burn.f90")
f.write_text((root / "net/private/net_burn.f90").read_text())
replace(
    f,
    "      module net_burn\n",
    """      module gear_mode
         logical :: use_gear = .false.
         integer :: variant = 0
      end module

      module net_burn
      use gear_mode, only: use_gear,variant
""",
)
replace(
    f,
    "         type(net_burn_options) :: opts",
    """         type(net_burn_options) :: opts
         integer :: nred, nlu
         real(dp) :: hin""",
)
replace(
    f,
    "         call netint( &",
    """         if (use_gear) then
            if (start/=0d0 .or. ntimes/=1) error stop 'not a fixed-state burn'
            call run_gear(species,ending_y,stopp,eps,odescal,max_steps,cv_f,cv_j,variant,nstep,nred,nlu,hin,ierr)
            naccpt=nstep
            nrejct=0
            if (present(stats)) then
               stats% first_step=hin
               stats% reductions=nred
               stats% factorizations=nlu
            end if
         else
         call netint( &""",
)
replace(
    f,
    "         if (dbg) write(*,*) 'done netint'",
    "         end if\n         if (dbg) write(*,*) 'done netint'",
)
replace(
    f,
    "         subroutine burner_combined(x,y,f,dfdy,ierr)",
    """         subroutine cv_f(t,y,f,ierr)
            real(dp) :: t,y(species),f(species),copy_y(species)
            integer :: ierr, i
            copy_y = y
            if (btest(variant,0) .and. any(y<0d0)) then
               ! Match the nonzero derivative at the clipping boundary.
               ! Only extend the residual at negative internal trial states.
               copy_y=max(y,0d0)
               call burner_combined(t,copy_y,f,dens_dfdy,ierr)
               if (ierr/=0) return
               do i=1,species
                  if (y(i)<0d0) f=f+dens_dfdy(:,i)*y(i)
               end do
            else
               call burner_derivs(t,copy_y,f,species,ierr)
            end if
         end subroutine
         subroutine cv_j(t,y,j,ierr)
            real(dp) :: t,y(species),j(species,species),copy_y(species)
            integer :: ierr
            copy_y = y
            call burner_jakob(t,copy_y,j,species,ierr)
         end subroutine

         subroutine burner_combined(x,y,f,dfdy,ierr)""",
)
f = Path("gear_replay.f90")
f.write_text((a / "replay_zones.f90").read_text())
replace(f, "subroutine replay_zones(id)", "subroutine replay_zones(id)\n   use gear_mode")
replace(
    f,
    "      if (mode == 99) then",
    "      use_gear = btest(mode,7)\n      variant = mode/256\n      if (mode == 99) then",
)
replace(
    f,
    "         if (ierr /= 0 .or. nstep /= nok + nbad) error stop 'incomplete burn'",
    """         if (ierr /= 0 .or. nstep /= nok + nbad) then
            !$omp critical(burn_trace)
            write(*,*) 'INCOMPLETE',k,mode,j,nstep,ierr,nfcn,njac,real(t1-t0,dp)/hz
            !$omp end critical(burn_trace)
            cycle
         end if""",
)
