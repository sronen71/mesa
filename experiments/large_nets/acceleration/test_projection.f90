! Independent moment checks for the constrained fallback in network_transfer.
program test_projection
   use const_def, only: dp
   use composition_projection, only: minimum_change
   use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
   implicit none
   real(dp) :: f(2,6), w(6), target(2), truth(6)
   integer :: k, ierr

   ! A rectangle with two duplicate species has a known minimum-norm
   ! distribution at its centre. At a corner only duplicates are allowed.
   f(1,:) = [0.4d0,0.4d0,0.5d0,0.5d0,0.4d0,0.5d0]
   f(2,:) = [7d0,8d0,7d0,8d0,7d0,8d0]
   call check([0.45d0,7.5d0])
   if (maxval(abs(w-1d0/6)) > 1d-13) error stop 'larger composition change than required'
   call check([0.4d0,7d0])
   if (maxval(abs(w-[0.5d0,0d0,0d0,0d0,0.5d0,0d0])) > 1d-12) error stop 'corner'
   call check([0.4d0,7.2d0])
   if (maxval(abs(w-[0.4d0,0.2d0,0d0,0d0,0.4d0,0d0])) > 1d-12) error stop 'edge'
   call reject([0.6d0,7.5d0])
   call reject([0.45d0,ieee_value(0d0,ieee_quiet_nan)])
   do k=1,100
      truth = abs(sin(real(k*[1,3,5,7,9,11],dp)))
      truth = truth/sum(truth)
      target = matmul(f,truth)
      call check(target)
      if (dot_product(w,w)>dot_product(truth,truth)+1d-12) error stop 'not a minimum'
   end do
   ! A collinear set. The infeasible target is inside both scalar ranges.
   f(1,:) = [0.4d0,0.42d0,0.44d0,0.46d0,0.48d0,0.5d0]
   f(2,:) = 10*f(1,:) + 3
   call check([0.45d0,7.5d0])
   call reject([0.45d0,7.8d0])
   f(1,:) = 0.5d0
   call check([0.5d0,7.5d0])
   call minimum_change(f(:,1:1),f(:,1),w(1:1),ierr)
   if (ierr/=0 .or. w(1)/=1d0) error stop 'singleton'
   print '(a)', 'projection tests passed'
contains
   subroutine check(goal)
      real(dp), intent(in) :: goal(2)
      call minimum_change(f,goal,w,ierr)
      if (ierr/=0) error stop 'feasible projection rejected'
      if (any(w<0) .or. abs(sum(w)-1)>1d-13) error stop 'probability simplex'
      if (maxval(abs(matmul(f,w)-goal))>1d-13) error stop 'moment drift'
   end subroutine
   subroutine reject(goal)
      real(dp), intent(in) :: goal(2)
      call minimum_change(f,goal,w,ierr)
      if (ierr==0) error stop 'infeasible projection accepted'
   end subroutine
end program
