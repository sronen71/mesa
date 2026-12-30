"""Instrument two burn kernels for offline GPU replays. Never time this build."""

from pathlib import Path
import os

base = Path(os.environ["MESA_DIR"]) / "net/private"


def replace(text, token, replacement):
    if text.count(token) != 1:
        raise RuntimeError(f"Unexpected source for {token}")
    return text.replace(token, replacement)


s = (base / "net_burn_support.f90").read_text()
s = replace(
    s,
    "      indx => indx_a",
    """      integer, save :: trace_fd = 0
      indx => indx_a""",
)
s = replace(
    s,
    "         del(i)   = yout(i)",
    """         if (present(stats) .and. i==1) then
            ! A shifted Jacobian and the first solve for every trial, even
            ! if the step is rejected later. Group by trial number in replay.
            !$omp critical (capture_shifts)
            if (trace_fd==0) then
               open(newunit=trace_fd,file='shifts.bin',form='unformatted',access='stream',status='new')
               write(trace_fd) nvar, nstep
            end if
            write(trace_fd) stats%factorizations,nstep,h,dens_dfdy,h*dydx,yout
            !$omp end critical (capture_shifts)
         end if
         del(i)   = yout(i)""",
)
Path("trace_shifts.f90").write_text(s)
s = (base / "net_derivs.f90").read_text()
s = replace(
    s,
    "         end do\n\n         contains\n\n         subroutine add(j,xh,xl,weight)",
    """         end do
         block
            integer, save :: trace_fd=0
            integer :: nvar, j
            nvar=size(hi)
            !$omp critical (capture_pairs)
            if (trace_fd==0) then
               open(newunit=trace_fd,file='pairs.bin',form='unformatted',access='stream',status='new')
               write(trace_fd) nvar,(first-1)/2
               do j=1,first-1,2
                  kind=n%g%reaction_reaclib_kind(j)
                  ir=n%g%reaction_id(j)
                  a=iso(reaction_inputs(2,ir))
                  b=iso(reaction_inputs(4,ir))
                  c=iso(reaction_outputs(2,ir))
                  d=0
                  if (kind==pn_kind .or. kind==ap_kind .or. kind==an_kind) d=iso(reaction_outputs(4,ir))
                  write(trace_fd) a,b,c,d
               end do
            end if
            write(trace_fd) n%y(1:nvar),n%rate_screened(1:first-1),hi,lo,uncertainty
            !$omp end critical (capture_pairs)
         end block

         contains

         subroutine add(j,xh,xl,weight)""",
)
Path("trace_pairs.f90").write_text(s)
