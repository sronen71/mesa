"""Generate temporary instrumentation in the build folder only."""

import os
from pathlib import Path

mesa = Path(os.environ["MESA_DIR"])
candidate = (mesa / "star/private/star_block_solver.f90").exists()


def patch(s, old, new, count=1):
    if old not in s:
        raise ValueError(f"Instrumentation is out of date at {old}")
    return s.replace(old, new, count)


p = mesa / Path("star/job/run_star_support.f90")
s = p.read_text()
s = patch(
    s,
    "integer :: result, model_number\n",
    """integer :: result, model_number
         real(dp) :: cpu_start, cpu_end, proposal
         integer(selected_int_kind(18)) :: tick_start, tick_end, tick_rate
         real(dp) :: timers(4)
         character(len=24) :: why
""",
    1,
)
s = patch(
    s,
    "call before_step_loop(s% id, ierr)",
    """call cpu_time(cpu_start)
         call system_clock(tick_start, tick_rate)
         timers = [s%time_solve_burn, s%time_solver_matrix, s%time_nonburn_net, s%time_struct_burn_mix]
         call before_step_loop(s% id, ierr)""",
    1,
)
# Measure an entire accepted step with all retries and redos. This second
# wall clock excludes startup and the final checkpoint save on both sides.
s = patch(
    s,
    "if (failed('after_step_loop',ierr)) return",
    """if (failed('after_step_loop',ierr)) return
         call system_clock(tick_end)
         timers = [s%time_solve_burn, s%time_solver_matrix, s%time_nonburn_net, s%time_struct_burn_mix] - timers
         write(*,'(a,1x,i0,5(1x,es25.16e3))') 'STEP_CLOCK',s%model_number, &
            real(tick_end-tick_start,dp)/tick_rate, timers""",
)
s = patch(
    s,
    "result = star_evolve_step(id, first_try)",
    """proposal = merge(s%dt_next, s%dt, first_try)
            result = star_evolve_step(id, first_try)""",
    1,
)
# In the standard driver a maximum-age termination bypasses the next
# timestep selector. For a matched-duration experiment that could allow
# a final interval which normally fails a hard abundance or energy limit.
# Ask the same controller on BOTH sides, preserving any retry it requests.
s = patch(
    s,
    "            if (result == keep_going) result = star_check_model(id)",
    """            if (result == keep_going) then
               result = star_check_model(id)
               if (result == terminate .and. s% termination_code == t_max_age .and. &
                     s% max_age_in_seconds > 0 .and. s% time >= s% max_age_in_seconds) then
                  block
                     integer :: decision
                     decision = star_pick_next_timestep(id)
                     write(*,'(a,2(1x,i0))') 'ENDPOINT_CHECK', s% model_number, decision
                     if (decision /= keep_going) then
                        result = decision
                        if (result == retry .or. result == redo) s% termination_code = 0
                     end if
                  end block
               end if
            end if""",
)
s = patch(
    s,
    "if (result == keep_going) exit step_loop",
    """why='-'
            if (s%why_Tlim>=1 .and. s%why_Tlim<=numTlim) why=dt_why_str(s%why_Tlim)
            call cpu_time(cpu_end)
            write(*,'(a,3(1x,i0),4(1x,es25.16e3),1x,a)') 'ATTEMPT',s%model_number, result, s%num_solver_iterations, &
                  proposal,s%dt,s%dt_next,cpu_end-cpu_start,trim(why)
            if (s% why_Tlim == Tlim_dX_nuc_drop .and. result == keep_going) then
               block
                  integer :: j, k
                  j = s% dX_nuc_drop_max_j
                  k = s% dX_nuc_drop_max_k
                  if (j >= 1 .and. j <= s% species .and. k >= 1 .and. k <= s% nz) then
                     write(*,'(a,2(1x,i0),1x,a,5(1x,es25.16e3))') 'NUC_LIMIT',s% model_number,k, &
                        trim(chem_isos% name(s% chem_id(j))),s% m(k)/msun,s% T(k),s% xa_old(j,k), &
                        s% xa(j,k),-s% dt*s% dxdt_nuc(j,k)
                  end if
               end block
            end if
            if (result == keep_going) exit step_loop""",
    1,
)
if candidate:
    s = patch(s, "call cpu_time(cpu_start)", "call replay_zones(s% id)\n         call cpu_time(cpu_start)")
front = (Path(__file__).parent / "front.inc").read_text()
s = patch(
    s,
    "      integer :: id_from_read_star_job = 0",
    """
      logical :: have_peak = .false.
      integer :: n_ranges = 0
      real(dp), allocatable :: source_inner(:), source_outer(:)
      real(dp) :: peak_left, peak_right, peak_center, dm_dt
      integer :: id_from_read_star_job = 0""",
)
s = patch(
    s,
    "call cpu_time(cpu_start)",
    """if (s%use_other_mesh_delta_coeff_factor) s%other_mesh_delta_coeff_factor => refine_front
         call cpu_time(cpu_start)""",
)
s = patch(
    s,
    "why='-'",
    """if (s%use_other_mesh_delta_coeff_factor .and. result == keep_going) call record_front(s)
            why='-'""",
)
s = patch(s, "      end module run_star_support", front + "\n      end module run_star_support")
signature = "logical function do_evolve_one_step(s, dbg, ierr) result(continue_evolve_loop)"
trial = "result = star_evolve_step(id, first_try)"
if candidate:
    s = patch(
        s,
        signature,
        signature
        + """
         use stellar_retry_test, only: retry_search, begin_search, bracket, choose_next
         type(retry_search) :: search""",
    )
    s = patch(
        s, "call cpu_time(cpu_start)", "call begin_search(s, search)\n         call cpu_time(cpu_start)"
    )
    s = patch(s, trial, trial + "\n            call bracket(s, search, result)")
    again = "            first_try = .false.\n\n         end do step_loop"
    s = patch(s, again, "            call choose_next(s, search, result)\n" + again)
Path("mon.f90").write_text(s)
if candidate and os.environ.get("TIME_METHODS") == "1":
    # Change only the single-star benchmark loop. MESA also calls
    # star_pick_next_timestep when preparing a final saved model.
    accept = "if (result == keep_going) result = star_pick_next_timestep(id)"
    t = patch(s, signature, signature + "\n         use stellar_bdf_test, only: bd_check, bd_commit")
    t = patch(t, trial, trial + "\n            call bd_check(s, result)")
    t = patch(t, accept, accept + "\n            call bd_commit(s, result)")
    Path("time_loop.f90").write_text(t)

# The stock hook precedes the gradient tests. Those take the minimum with
# their own limits, erasing a factor of two where the limits are tighter.
# Apply the experimental factor to the resulting limits, before smoothing.
# The copied module is only linked into these benchmark executables.
s = (mesa / "star/private/adjust_mesh_support.f90").read_text()
start = s.index("            if (s% use_other_mesh_delta_coeff_factor) then")
end = s.index("            do j=1,num_mesh_logX", start)
hook = s[start:end]
s = s[:start] + s[end:]
smooth = "            if (s% mesh_delta_coeff_factor_smooth_iters > 0)"
Path("front_mesh.f90").write_text(patch(s, smooth, hook + smooth))

p = mesa / Path("star/private/star_solver.f90")
s = patch(
    p.read_text(),
    "if (ierr == 0) call solve_bcyclic_mtx(ierr)",
    """if (ierr == 0) call solve_bcyclic_mtx(ierr)
               if (ierr == 0 .and. iter == 1) then
                  block
                     integer :: fd, n
                     character(24) :: capture
                     call get_environment_variable('CAPTURE', capture)
                     if (len_trim(capture) > 0) then
                        read(capture,*) n
                        if (s%model_number == n .and. s% retry_cnt == 0) then
                           open(newunit=fd,file='matrix.bin',form='unformatted',access='stream',status='replace')
                           write(fd) nvar,nz,s%nvar_hydro, s%model_number
                           write(fd) lblk, dblk, ublk, b, soln
                           close(fd)
                        end if
                     end if
                  end block
               end if""",
    1,
)
# Record the margin above the actual rejection threshold at the decision.
# Requires no extra equation evaluation or solver change.
for kind, quantity, minimum, factor in (
    ("max", "max_residual", "max_resid_min", "max_resid_jump_limit"),
    ("avg", "residual_norm", "resid_norm_min", "resid_norm_jump_limit"),
):
    stop = f"call oops('{kind} residual jumped')"
    s = patch(s, stop, f"""write(*,'(a,1x,a,4(1x,i0),4(1x,es24.15e3))') 'REJECT_RES', '{kind}', &
                           s% model_number, iter, max_resid_j, max_resid_k, &
                           {quantity}, {minimum}, s% {factor}, s% dt
                        {stop}""")

if candidate:
    s = patch(
        s,
        "      module star_solver\n",
        "      module star_solver\n      use stellar_retry_test, only: probe_complete\n",
    )
    s = patch(
        s,
        "               s% solver_adjust_iter = 0",
        """               s% solver_adjust_iter = 0
               if (probe_complete(s,iter)) then
                  call oops('test correction')
                  exit iter_loop
               end if""",
    )
if "try_hydro_step" in s:
    s = patch(
        s, "               check_residual: do",
        """               write(*,'(a,2(1x,i0),2(1x,l1),2(1x,es15.7e3))') 'NEWTON_STEP', &
                  s% model_number,iter,reduced,linearized,max_abs_correction,coeff
               check_residual: do""",
    )
    s = patch(
        s, "               if (s% use_other_solver_monitor .and. &",
        """               write(*,'(a,4(1x,i0),2(1x,l1),4(1x,es15.7e3))') 'NEWTON_RES', &
                  s% model_number,iter,max_resid_j,max_resid_k,passed_tol_tests,linearized, &
                  max_residual,residual_norm,tol_max_residual,tol_residual_norm
               if (s% use_other_solver_monitor .and. &""",
    )
Path("dump.f90").write_text(s)

if candidate:
    # An independent audit build checks every LU and every shared RHS.
    s = (mesa / "net/private/net_burn_support.f90").read_text()
    s = patch(
        s,
        "integer, target :: indx_a(nvar)",
        """
      integer, parameter :: hp = selected_real_kind(18)
      real(hp) :: original(nvar,nvar), b0(nvar), x0(nvar), scale, defect
      integer, target :: indx_a(nvar)""",
    )
    s = patch(
        s,
        "if (present(stats)) call system_clock(tick,hz)",
        """
      original = real(dmat,hp)
      if (present(stats)) call system_clock(tick,hz)""",
    )
    s = patch(
        s,
        "! use yout as temporary storage; the first step",
        """
      do i=1,nvar
         if (indx(i) < i .or. indx(i) > nvar) error stop 'invalid pivot'
      end do
      b0 = real(h*dydx,hp)""",
    )
    s = patch(
        s,
        "del(i)   = yout(i)",
        """
         if (i == 1) then
            x0 = real(yout,hp)
            defect = maxval(abs(matmul(original,x0)-b0))
            scale = maxval(matmul(abs(original),abs(x0))+abs(b0))
            if (.not. (defect <= 128*nvar*epsilon(1d0)*scale)) error stop 'LU residual'
         end if
         del(i)   = yout(i)""",
    )
    Path("verify_lu.f90").write_text(s)
    s = (mesa / "net/private/net_burn.f90").read_text()
    s = patch(
        s,
        "call jakob_or_derivs(x,y,f,dfdy,ierr)",
        """
            block
               real(dp) :: y2(species), f2(species), empty(0,species)
               logical :: use_shortcut
               y2 = y
               call jakob_or_derivs(x,y,f,dfdy,ierr)
               if (ierr /= 0) return
               ! Recompute all raw rates and use the full equation of state.
               refresh = [1,num_reactions]
               use_shortcut = opts%eta_only
               opts%eta_only = .false.
               call jakob_or_derivs(x,y2,f2,empty,ierr)
               opts%eta_only = use_shortcut
               if (ierr /= 0) error stop 'standalone RHS failed'
               if (any(f2 /= f) .or. any(y2 /= y)) error stop 'shared RHS mismatch'
            end block""",
    )
    Path("verify_rhs.f90").write_text(s)
    # Re-evaluate the same midpoint in the original precision. Compare after
    # conversion to the actual mass-fraction derivative returned by eval_net.
    s = (mesa / "net/private/net_eval.f90").read_text()
    s = patch(
        s,
        "logical :: try_pair_rhs, retry_in_quad",
        """
         logical :: try_pair_rhs, retry_in_quad, compare_rhs
         real(dp) :: fast_rhs(num_isos), fast_loss, fast_categories(num_categories)""",
    )
    s = patch(
        s,
        "try_pair_rhs = .false.",
        """compare_rhs = .false.
         try_pair_rhs = .false.""",
    )
    s = patch(
        s,
        "if (ierr /= 0 .or. .not. retry_in_quad) exit",
        """
            if (ierr /= 0) exit
            if (try_pair_rhs .and. just_dxdt .and. .not. retry_in_quad) then
               do i = 1,num_isos
                  fast_rhs(i) = chem_isos%Z_plus_N(g%chem_id(i))*n%dydt(i_rate,i)
               end do
               fast_loss = n%eps_neu_total
               fast_categories = n%eps_nuc_categories
               compare_rhs = .true.
               retry_in_quad = .true.
            end if
            if (.not. retry_in_quad) exit
            call get_rates_with_screening(n, ierr, values_only=.false.)
            if (ierr /= 0) error stop 'full screening failed'""",
    )
    s = patch(
        s,
        "if (.not. just_dxdt) call store_partials(n)",
        """
         if (compare_rhs) then
            if (any(n%dxdt /= fast_rhs)) error stop 'compensated RHS mismatch'
            if (fast_loss /= n%eps_neu_total) error stop 'midpoint neutrino mismatch'
            if (any(fast_categories*Qconv /= n%eps_nuc_categories)) error stop 'midpoint categories mismatch'
         end if
         if (.not. just_dxdt) call store_partials(n)""",
    )
    Path("verify_eval.f90").write_text(s)
