! Experimental, fixed-network GPU adapter. The stellar driver owns scheduling.
! All rates, sampling bounds and endpoint checks use the current MESA state.
module stellar_gpu
   use iso_c_binding, only: c_int, c_double
   use ieee_arithmetic, only: ieee_is_finite
   use const_def, only: dp, ln10, Qconv
   use math_lib
   use star_private_def, only: star_info
   use net_def, only: Net_Info, Net_General_Info, net_other_net_derivs, get_net_ptr
   use rates_def, only: chugunov_screening, do_ecapture, std_reaction_Qs, std_reaction_neuQs, &
      reaction_inputs, reaction_outputs, reaction_screening_info, reaction_Name, reaction_ye_rho_exponents
   use chem_def, only: chem_isos, num_categories
   use chem_lib, only: get_Q, basic_composition_info
   implicit none
   private
   include 'guard.inc'
   type, public :: burn_queue
      real(dp), allocatable :: packets(:,:), results(:,:)
      integer, allocatable :: slot(:), zones(:)
      logical, allocatable :: done(:)
      integer :: mode, wave, count, cpu, launched, batches
      real(dp) :: t0, startup, prep, run, kernel
   end type
   public :: gpu_prepare, gpu_finish, stellar_gpu_init, stellar_gpu_run, gpu_eligible, ni, no
   interface
      integer(c_int) function stellar_gpu_init(capacity,eps,odescal,dt) bind(C)
         import c_int,c_double
         integer(c_int), value :: capacity
         real(c_double), value :: eps,odescal,dt
      end function
      integer(c_int) function stellar_gpu_run(count,packet,result,limit,seconds) bind(C)
         import c_int,c_double
         integer(c_int), value :: count,limit
         real(c_double), intent(in) :: packet(*)
         real(c_double), intent(out) :: result(*),seconds
      end function
   end interface
contains
   logical function gpu_eligible(s,screening_mode)
      type(star_info), pointer :: s
      integer, intent(in) :: screening_mode
      type(Net_General_Info), pointer :: g
      integer :: i,j,w,weak,r,check,v(6),u(8),z(3)
      gpu_eligible = .false.
      if (s% species /= ns .or. s% num_reactions /= nr) return
      if (.not. s% op_split_burn_fast .or. .not. s% op_split_burn_conservative) return
      if (s% use_other_net_derivs .or. s% use_other_screening .or. s% use_other_rate_get) return
      if (s% use_other_split_burn .or. s% use_other_net_get .or. associated(net_other_net_derivs)) return
      if (screening_mode /= chugunov_screening .or. do_ecapture .or. s% solver_test_net_partials) return
      if (any(s% rate_factors(:) /= 1d0)) return
      if (s% weak_rate_factor /= 1d0 .or. s% reaction_neuQs_factor /= 1d0) return
      call get_net_ptr(s% net_handle,g,check)
      if (check /= 0) return
      if (g% doing_approx21 .or. g% use_3a_fl87 .or. g% fill_arrays_with_NaNs) return
      if (g% num_wk_reactions /= nw .or. g% num_reactions /= nr .or. g% num_isos /= ns) return
      do i=1,ns
         j = g% chem_id(i)
         if (j <= 0) return
         if (chem_isos% name(j) /= nuclei(i) .or. chem_isos% Z(j) /= charges(i)) return
         if (chem_isos% Z_plus_N(j) /= masses(i)) return
      end do
      do i=1,nr
         r = g% reaction_id(i)
         if (reaction_Name(r) /= names(i)) return
         v = reaction_inputs(:,r)
         u = reaction_outputs(:,r)
         z = reaction_screening_info(:,r)
         do j=2,6,2
            if (v(j)>0) v(j) = g% net_iso(v(j))
         end do
         do j=2,8,2
            if (u(j)>0) u(j) = g% net_iso(u(j))
         end do
         do j=1,3
            if (z(j)>0) then
               z(j) = int(chem_isos% Z(z(j)))
            else
               z(j) = -1
            end if
         end do
         weak = 0
         w = g% weak_reaction_index(i)
         if (w>0) then
            if (g% weaklib_ids(w)>0) weak = w
         end if
         if (any(metadata(:,i) /= [g% reaction_reaclib_kind(i),weak,reaction_ye_rho_exponents(1,r), &
                z,v,u,reaction_ye_rho_exponents(2,r)])) return
      end do
      gpu_eligible = .true.
   end function

   subroutine zone_rates(s,k,xa,n,loss,ierr)
      use eos_lib, only: eosDT_get_eta
      use net_lib, only: net_get
      type(star_info), pointer :: s
      integer, intent(in) :: k
      real(dp), intent(in) :: xa(:)
      type(Net_Info) :: n
      real(dp), intent(out) :: loss
      integer, intent(out) :: ierr
      type(Net_General_Info), pointer :: g
      real(dp) :: T,rho,lt,lr,eta,detad,detat,xh,xhe,z,abar,zbar,z2bar,z53bar,ye,mc,sx
      real(dp) :: heat,dhdd,dhdt,dhdy(ns),f(ns),dfdd(ns),dfdt(ns),jac(ns,ns),cats(num_categories),x(ns)
      call get_net_ptr(s% net_handle,g,ierr)
      if (ierr/=0) return
      lt=s% lnT(k)/ln10
      lr=s% lnd(k)/ln10
      T=exp10(lt)
      rho=exp10(lr)
      x=min(1d0,max(xa/masses,1d-30))*masses
      call basic_composition_info(ns,g% chem_id,x,xh,xhe,z,abar,zbar,z2bar,z53bar,ye,mc,sx)
      call eosDT_get_eta(s% eos_handle,ns,g% chem_id,g% net_iso,x,rho,lr,T,lt,eta,detad,detat,ierr)
      if (ierr/=0) return
      call net_get(s% net_handle,.true.,n,ns,nr,x,T,lt,rho,lr,abar,zbar,z2bar,ye,eta,detat,detad, &
          s% rate_factors,s% weak_rate_factor,std_reaction_Qs,std_reaction_neuQs, &
          heat,dhdd,dhdt,dhdy,f,dfdd,dfdt,jac,chugunov_screening,cats,loss,ierr)
   end subroutine

   subroutine gpu_prepare(s,k,packet,ierr)
      use net_eval, only: get_weaklib_rates
      type(star_info), pointer :: s
      integer, intent(in) :: k
      real(dp), intent(out) :: packet(:)
      integer, intent(out) :: ierr
      type(Net_Info) :: n
      real(dp) :: loss,step
      integer :: j,p
      call zone_rates(s,k,s% xa(:,k),n,loss,ierr)
      if (ierr/=0) return
      packet(1:3) = [n% temp,n% rho,n% ye]
      packet(4:3+ns) = s% xa(:,k)
      packet(4+ns:3+ns+nr) = n% rate_raw(:nr)
      step = 0.5d0*sqrt(s% op_split_burn_eps)
      do j=-2,2
         n% ye = packet(3)*exp(j*step)
         call get_weaklib_rates(n,ierr)
         if (ierr/=0) return
         p = 3+ns+nr+2*nw*(j+2)
         packet(p+1:p+nw) = n% lambda(1:nw)
         packet(p+nw+1:p+2*nw) = n% Qneu(1:nw)
      end do
      if (packet(3)<=0 .or. any(.not. ieee_is_finite(packet))) ierr=-1
   end subroutine

   ! Only commit after the device and host have both accepted this zone.
   subroutine gpu_finish(s,k,dt,packet,result,heat,loss,steps,ierr)
      type(star_info), pointer :: s
      integer, intent(in) :: k
      real(dp), intent(in) :: dt,packet(:),result(:)
      real(dp), intent(out) :: heat,loss
      integer, intent(out) :: steps,ierr
      integer :: i,j,p,id
      type(Net_Info) :: n
      real(dp) :: eps,u,alpha(5),pred(nw),tol,dx,x(ns)
      ierr = -1
      if (result(1)/=0d0 .or. any(.not.ieee_is_finite(result))) return
      steps = nint(result(2))
      if (steps < 1 .or. steps > s% burn_steps_hard_limit) return
      eps = s% op_split_burn_eps
      tol = max(ns*epsilon(1d0)*sum(abs(s% xa(:,k))),eps*s% op_split_burn_odescal)
      x = result(11:10+ns)
      if (minval(x)<0d0 .or. maxval(x)>1d0+tol .or. abs(sum(x-s% xa(:,k)))>tol) return
      call zone_rates(s,k,x,n,loss,ierr)
      if (ierr/=0) return
      ierr=-1
      u=2d0*log(n% ye/packet(3))/sqrt(eps)
      if (.not.ieee_is_finite(u) .or. abs(u)>2d0) return
      ! Compare interpolated weak rates with a fresh MESA evaluation.
      alpha = [(u-2)*(u-1)*u*(u+1)/24, -(u-2)*(u-1)*u*(u+2)/6, &
         (u-2)*(u-1)*(u+1)*(u+2)/4, -(u-2)*u*(u+1)*(u+2)/6, (u-1)*u*(u+1)*(u+2)/24]
      pred = 0
      do j=1,5
         p = 3+ns+nr+2*nw*(j-1)
         pred = pred+alpha(j)*packet(p+1:p+nw)
      end do
      if (any(.not.ieee_is_finite(n% lambda(:nw))) .or. any(.not.ieee_is_finite(pred))) return
      if (any(abs(pred-n% lambda(:nw)) > eps*max(abs(n% lambda(:nw)),s% op_split_burn_odescal/dt))) return
      heat=0
      do i=1,ns
         id=n% g% chem_id(i)
         dx=x(i)-s% xa(i,k)
         heat=heat+get_Q(chem_isos,id)*dx/masses(i)
      end do
      heat=heat*Qconv/dt-loss
      if (.not.ieee_is_finite(heat) .or. .not.ieee_is_finite(loss)) return
      s% xa(:,k)=x
      ierr=0
   end subroutine
end module stellar_gpu
