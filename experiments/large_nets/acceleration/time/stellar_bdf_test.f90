! Single-star, fixed-mass, fixed-grid time integration experiment.
! This state belongs to a single run of the separate benchmark executable.
module stellar_bdf_test
   use const_def, only: dp
   use star_private_def, only: star_info, keep_going, redo
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: bd_begin, bd_finish, bd_energy, bd_check, bd_commit
   public :: bd_on, bd_a, bd_b, bd_dx, bd_dv, bd_dr, bd_de, bd_dke, bd_dpe
   logical :: bd_on = .false., valid = .false., sampled = .false.
   integer :: last_model = -1, depth = 0, accepted = 0
   real(dp) :: bd_a = 1, bd_b = 0
   real(dp) :: rejected_h = 0, rejected_error = 0, half_step = 0
   real(dp) :: prior_dt = 0, older_dt = 0, prior_mass = 0, prior_sources = 0
   real(dp) :: next_sources, ceiling_dt, probe_dt = 0
   real(dp), allocatable :: bd_dx(:,:), bd_dv(:), bd_dr(:), bd_de(:), bd_dke(:), bd_dpe(:), prior_dq(:)
   ! Increment of each differential variable, including trace isotopes.
   real(dp), allocatable :: change(:,:), prev(:,:), older(:,:), probe(:,:)
   real(dp), allocatable :: dr(:), de(:), dke(:), dpe(:)
contains
   subroutine bd_begin(s)
      use star_utils, only: current_min_xa_hard_limit, current_sum_xa_hard_limit
      type(star_info), pointer :: s
      real(dp) :: r, lo, hi, x0(s% species)
      integer :: n,k
      n = s% nz
      bd_on = .false.
      bd_a = 1
      bd_b = 0
      valid = .false.
      if (s% okay_to_remesh .or. s% op_split_burn .or. s% rotation_flag .or. s% RSP_flag .or. &
         s% RSP2_flag .or. s% u_flag .or. s% using_velocity_time_centering .or. &
         s% MLT_option == 'TDC' .or. s% energy_eqn_option /= 'dedt' .or. &
         s% do_element_diffusion .or. s% do_conv_premix .or. s% mstar_dot /= 0d0 .or. &
         s% use_compression_outer_BC .or. s% drag_coefficient > 0d0) &
         error stop 'time test requires coupled, fixed mass/mesh, dedt, steady MLT'
      if (depth > 0) then
         if (last_model+1 /= s% model_number .or. s% mstar /= prior_mass .or. &
            size(prior_dq)/=n .or. size(bd_dx,1)/=s% species) error stop 'inconsistent time history'
         if (any(s% dq(:n)/=prior_dq)) error stop 'time test requires a fixed mesh'
         r = s% dt/prior_dt
         bd_on = s% x_logical_ctrl(97) .and. s% retry_cnt==0 .and. r>0d0 .and. r<1d0+sqrt(2d0)
         if (bd_on .and. s% v_flag) then
            if (any(abs(s% v_start(:n))>=s% csound_start(:n))) then
               print *, 'BDF_SONIC',s% model_number
               bd_on = .false.
            end if
         end if
         if (bd_on) then
            bd_a = (1d0+2d0*r)/(1d0+r)
            bd_b = r*r/(1d0+r)
            ! Check the effective initial composition against MESA's own
            ! domain limits. Restart at order one without projecting history.
            lo = current_min_xa_hard_limit(s)
            hi = current_sum_xa_hard_limit(s)
            do k=1,n
               x0 = s% xa_start(:s% species,k) + (bd_b/bd_a)*bd_dx(:,k)
               if (minval(x0)<lo .or. maxval(x0)>1d0-lo .or. sum(max(0d0,-x0))>hi) then
                  print *, 'BDF_HISTORY_OUTSIDE',s% model_number,k,minval(x0)
                  bd_on = .false.
                  bd_a = 1
                  bd_b = 0
                  exit
               end if
            end do
         end if
      else
         if (.not. allocated(change)) then
            allocate(change(4+s% species,n),dr(n),de(n),dke(n),dpe(n))
         end if
      end if
      print *, 'BDF_ORDER',s% model_number,merge(2,1,bd_on),bd_a,bd_b
   end subroutine

   subroutine bd_finish(s)
      use star_utils, only: get_dke_dt_dpe_dt
      use math_lib, only: expm1
      type(star_info), pointer :: s
      integer :: k, n, ierr
      real(dp) :: dummy(4)
      n = s% nz
      change(1,:) = s% dxh_lnd(:n)
      change(2,:) = s% dxh_lnT(:n)
      change(3,:) = s% dxh_lnR(:n)
      change(4,:) = 0
      if (s% v_flag) change(4,:) = s% dxh_v(:n)
      change(5:,:) = s% xa_sub_xa_start(:s% species,:n)
      de = s% energy(:n) - s% energy_start(:n)
      do k=1,n
         dr(k) = s% r_start(k)*expm1(s% dxh_lnR(k))
         call get_dke_dt_dpe_dt(s,k,1d0,dke(k),dummy(1),dummy(2),dpe(k),dummy(3),dummy(4),ierr)
         if (ierr/=0) error stop 'failed to obtain energy histories'
      end do
   end subroutine

   subroutine bd_energy(s, sources)
      type(star_info), pointer :: s
      real(dp), intent(inout) :: sources
      if (bd_on) sources = (sources + bd_b*prior_sources)/bd_a
      next_sources = sources
      valid = .true.
   end subroutine

   real(dp) function local_error(s, h) result(err)
      ! First and second backward divided differences estimate the local
      ! defect. Convert to a state increment using the leading BDF weight.
      type(star_info), pointer :: s
      real(dp), intent(in) :: h
      integer :: k
      real(dp) :: p,q,d(4+s% species),dold(4+s% species)
      p = prior_dt
      q = older_dt
      err = 0
      do k=1,s% nz
         if (depth == 0) then
            ! Extrapolate from a longer implicit Euler trial of length H.
            d = h/(probe_dt-h)*(h/probe_dt*probe(:,k)-change(:,k))
         else
            d = (change(:,k)/h - prev(:,k)/p)/(h+p)
            if (bd_on .and. depth>=2) then
               dold = (prev(:,k)/p - older(:,k)/q)/(p+q)
               d = (h+p)/(h+p+q)*(d-dold)
            end if
            d = h*h/bd_a*d
         end if
         if (.not. all(ieee_is_finite(d))) error stop 'nonfinite local error'
         err = max(err,maxval(abs(d(1:3))),0.5d0*sum(abs(d(5:))))
         if (s% v_flag) err = max(err,abs(d(4))/s% csound_start(k))
      end do
   end function

   subroutine bd_check(s,result)
      type(star_info), pointer :: s
      integer, intent(inout) :: result
      real(dp) :: h,err,tol,fac,exponent
      integer :: power
      if (result/=keep_going) return
      if (.not. valid) error stop 'missing energy check'
      h = s% dt
      ceiling_dt = huge(1d0)
      tol = s% x_ctrl(97)
      if (tol<=0d0) return
      if (depth == 0 .and. (.not. sampled .or. h>=probe_dt)) then
         probe_dt = h
         probe = change
         sampled = .true.
         s% dt = 0.5d0*h
         result = redo
         print *, 'ERROR_PROBE',s% model_number,h
         return
      end if
      err = local_error(s,h)
      power = merge(3,2,bd_on.and.depth>=2)
      ! When a sharp change breaks the smooth error law, estimate its
      ! exponent from trials starting at the same accepted state.
      exponent = real(power,dp)
      if (err>tol .and. rejected_h>h .and. rejected_error>tol) then
         exponent = max(1d0,min(exponent,log(err/rejected_error)/log(h/rejected_h)))
      end if
      ! A safety factor and a twofold growth ceiling apply to both orders.
      ! MESA may impose a stricter timestep for any of its physical limits.
      fac = 2d0
      if (err>0) fac = min(fac,0.9d0*(tol/err)**(1d0/exponent))
      ceiling_dt = h*fac
      print *, 'LOCAL_ERROR',s% model_number,power-1,h,err,tol,ceiling_dt
      if (err>tol) then
         if (ceiling_dt<s% min_timestep_limit) error stop 'time error requires less than minimum timestep'
         rejected_h = h
         rejected_error = err
         s% dt = ceiling_dt
         result = redo
      end if
   end subroutine

   subroutine bd_commit(s,result)
      type(star_info), pointer :: s
      integer, intent(in) :: result
      if (result/=keep_going) return
      accepted = accepted+1
      rejected_h = 0
      rejected_error = 0
      if (ceiling_dt < s% dt_next) then
         print *, 'ERROR_CAP',s% model_number,s% dt_next,ceiling_dt
         s% dt_next = ceiling_dt
      end if
      ! Controlled step-doubling test. Preserve the accepted history and
      ! never lengthen a step limited by the usual stellar checks.
      if (s% x_integer_ctrl(97) > 0) then
         if (accepted==s% x_integer_ctrl(97)) half_step = 0.5d0*s% dt_next
         if (accepted>=s% x_integer_ctrl(97) .and. accepted<=s% x_integer_ctrl(97)+1) &
            s% dt_next = min(s% dt_next,half_step)
      end if
      if (depth>0) older = prev
      prev = change
      older_dt = prior_dt
      prior_dt = s% dt
      prior_mass = s% mstar
      prior_dq = s% dq(:s% nz)
      prior_sources = next_sources
      bd_dx = change(5:,:)
      bd_dv = change(4,:)
      bd_dr = dr
      bd_de = de
      bd_dke = dke
      bd_dpe = dpe
      last_model = s% model_number
      depth = min(2,depth+1)
   end subroutine
end module

