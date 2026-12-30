! Test invariants and changes of units independently of the stellar test data.
program test_burn
   use const_def, only: dp
   use net_burn_support, only: netint, midpoint_derivs, thermal_jacobian
   use net_def, only: net_burn_options, net_burn_stats
   implicit none
   type(net_burn_options) :: opts
   type(net_burn_stats) :: stats
   real(dp), parameter :: a(2) = [1d0,2d0], tol = 1d-7, floor_y = 1d-5
   real(dp) :: rate, y(2), jac(2,2), m(2,2), expected(2), dt, first
   integer :: ierr, good, reduced, steps, k, failures, callbacks
   real(dp) :: v3(3), copy3(3), j3(3,3), f3(3), t3

   failures = 0

   opts% conservative = .true.
   opts% combined_derivs = .true.
   do k = -6,6,3
      ! The exchange conserves Y1 + 2 Y2. Scaling all rates by a constant
      ! and time by its inverse must leave the trajectory unchanged.
      rate = 10d0**k
      dt = 1d0/rate
      y = [0.75d0,0.125d0]
      expected(1) = 0.5d0 + 0.25d0*exp(-2d0*rate*dt)
      expected(2) = (1d0-expected(1))/2d0
      opts% use_lapack = mod(k,2) == 0
      call run()
      if (k == -6) first = stats% first_step*rate
      if (abs(stats% first_step*rate-first) > 32*epsilon(1d0)*first) error stop 'first step depends on units'
   end do
   rate = 0d0
   dt = 2d0
   y = [0.5d0,0.25d0]
   expected = y
   call run()
   if (stats% first_step /= dt .or. steps /= 1) error stop 'stationary system'
   opts% use_original_start = .true.
   call run()
   if (stats% first_step /= 1d-16) error stop 'original first trial'
   opts% use_original_start = .false.
   failures = 2
   callbacks = 0
   call netint(0d0,1d-16,1d-28,500,dt,y,tol,2,2,good,reduced,steps,floor_y,jac,m, &
      rhs,jacobian,finish,ierr,opts,stats,both,a)
   if (ierr/=0 .or. reduced/=2 .or. stats% reductions/=2) error stop 'repeated reduction'
   if (callbacks/=good+1 .or. good+reduced/=steps) error stop 'accepted after reduction'
   ! A negative intermediate mole fraction must not be overwritten. Both
   ! abundance and temperature derivatives use the signed linear extension.
   t3=0d0
   v3=[-1d-8,0.25d0,-2d0]
   copy3=v3
   j3=0d0
   j3(:,1)=[-2d0,1d0,3d0]
   call midpoint_derivs(t3,v3,f3,3,2,j3,admissible,ierr)
   if (ierr/=0 .or. any(v3/=copy3)) error stop 'mutation of midpoint'
   if (maxval(abs(f3-j3(:,1)*v3(1)))>1d-20) error stop 'signed extension'
   call test_thermal()
   print '(a)', 'burn tests passed'

contains
   subroutine test_thermal()
      real(dp), parameter :: t=3d0, h=1d-5, mass(2)=[4d0,56d0]
      real(dp) :: v(3), d(3), jf(3,3), numerical(3)
      integer :: j
      v=[0.5d0/mass(1),0.5d0/mass(2),log(t)]
      jf=0d0
      call thermal_jacobian(mass,t,t+4d0,t,2.5d0*t,[t,4d0*t],2.5d0,[-0.5d0,0.5d0],jf)
      do j=1,3
         d=0d0
         d(j)=h
         numerical=(thermal_rhs(v+d,mass)-thermal_rhs(v-d,mass))/(2d0*h)
         if (j==3.and.maxval(abs(numerical(1:2)-jf(1:2,3)))>1d-9) error stop 'thermal column'
         if (abs(numerical(3)-jf(3,j))>1d-9) error stop 'thermal row'
      end do
   end subroutine

   function thermal_rhs(v,mass) result(f)
      real(dp),intent(in) :: v(3),mass(2)
      real(dp) :: x(2),f(3),t
      t=exp(v(3))
      x=v(:2)*mass
      f(:2)=[-t*x(1),t*x(1)]/mass
      f(3)=(x(1)+4d0*x(2))/(t+4d0)
   end function

   subroutine admissible(t,v,f,n,err)
      real(dp) :: t,v(:),f(:)
      integer, intent(in) :: n
      integer, intent(out) :: err
      if (v(1)<0 .or. v(2)/=copy3(2) .or. v(3)/=copy3(3)) error stop 'projected state'
      f=j3(:,1)*v(1)
      err=0
   end subroutine admissible

   subroutine run()
      callbacks=0
      call netint(0d0,1d-16,1d-28,500,dt,y,tol,2,2,good,reduced,steps,floor_y,jac,m, &
         rhs,jacobian,finish,ierr,opts,stats,both,a)
      if (ierr /= 0 .or. steps /= good+reduced) error stop 'incomplete burn'
      if (.not. all(abs(y-expected) <= tol)) error stop 'analytic solution'
      if (abs(dot_product(a,y)-1d0) > tol*floor_y) error stop 'mass drift'
      if (stats% factorizations < 2*steps) error stop 'LU count'
   end subroutine run

   subroutine rhs(t,v,f,n,err)
      real(dp) :: t,v(:),f(:)
      integer, intent(in) :: n
      integer, intent(out) :: err
      if (t>0 .and. failures>0) then
         failures=failures-1
         err=-1
         return
      end if
      f(1) = rate*(2d0*v(2)-v(1))
      f(2) = -0.5d0*f(1)
      err = 0
   end subroutine rhs

   subroutine jacobian(t,v,j,n,err)
      real(dp) :: t,v(:),j(:,:)
      integer, intent(in) :: n
      integer, intent(out) :: err
      j(:,1) = [-rate,0.5d0*rate]
      j(:,2) = [2d0*rate,-rate]
      err = 0
   end subroutine jacobian

   subroutine both(t,v,f,j,err)
      real(dp) :: t,v(:),f(:),j(:,:)
      integer, intent(out) :: err
      call rhs(t,v,f,2,err)
      call jacobian(t,v,j,2,err)
   end subroutine both

   subroutine finish(n,t,v,err)
      integer, intent(in) :: n
      real(dp), intent(in) :: t,v(:)
      integer, intent(out) :: err
      callbacks=callbacks+1
      err = 0
   end subroutine finish
end program test_burn
