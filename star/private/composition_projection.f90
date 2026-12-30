! Non-negative redistribution of the mass of nuclei absent from a smaller
! network. Minimise ||w||_2^2/2 with sum(w)=1 and two prescribed moments.
! Returning an error is preferable to changing the target moments.
module composition_projection
   use const_def, only: dp, qp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: minimum_change

   ! Work in higher precision to handle collinear nuclides and small weights
   ! on the boundary of the convex hull. Inputs and outputs are binary64.
   real(qp), parameter :: tol = epsilon(1d0)
   integer, parameter :: max_iter = 2*digits(1.0_qp)

contains

   subroutine minimum_change(features, target, weights, ierr)
      real(dp), intent(in) :: features(:,:), target(2)
      real(dp), intent(out) :: weights(:)
      integer, intent(out) :: ierr
      real(qp) :: q(size(weights)), b(size(weights)), w(size(weights))
      real(qp) :: lo, hi, v, offset, slope, vq, vb, cov, sample, residual
      integer :: iter, n
      logical :: ok

      ierr = -1
      weights = 0
      n = size(weights)
      if (n == 0 .or. size(features,1) /= 2 .or. size(features,2) /= n) return
      if (.not. all(ieee_is_finite(features)) .or. .not. all(ieee_is_finite(target))) return
      q = real(features(1,:),qp)-real(target(1),qp)
      b = real(features(2,:),qp)-real(target(2),qp)
      q = q/max(1.0_qp,maxval(abs(real(features(1,:),qp))))
      b = b/max(1.0_qp,maxval(abs(real(features(2,:),qp))))
      if (minval(q)>tol .or. maxval(q)<-tol .or. minval(b)>tol .or. maxval(b)<-tol) return
      ! Equal charge fractions often occur along an alpha chain.
      where (abs(q) <= tol) q = 0
      where (abs(b) <= tol) b = 0

      ! The optimal w is the positive part of an affine function of the
      ! two moments. For fixed binding-energy multiplier v first satisfy
      ! the charge constraint. The remaining moment is nondecreasing in v.
      v = 0
      lo = -huge(v)
      hi = huge(v)
      do iter=1,max_iter
         call match_charge(q,b*v,w,vq,ok)
         if (.not. ok) return
         residual = dot_product(w,b)
         if (abs(residual) <= tol) then
            weights = real(w,dp)
            if (all(weights >= 0) .and. abs(sum(w)-1) <= tol .and. abs(dot_product(w,q)) <= tol) ierr = 0
            return
         end if
         ! On the active face the derivative is the energy variance
         ! after projecting out the constant and charge rows.
         sample = count(w>0)
         offset = sum(b,mask=w>0)/sample
         vb = sum((b-offset)**2,mask=w>0)
         cov = sum(q*(b-offset),mask=w>0)
         slope = vb
         if (vq>0) slope = slope - cov*cov/vq
         call next_multiplier(v,residual,slope,lo,hi)
      end do
   end subroutine minimum_change

   subroutine match_charge(q,base,w,slope,ok)
      real(qp), intent(in) :: q(:),base(:)
      real(qp), intent(out) :: w(:),slope
      logical, intent(out) :: ok
      real(qp) :: multiplier,lo,hi,residual,offset
      integer :: iter

      ok = .false.
      multiplier = 0
      lo = -huge(lo)
      hi = huge(hi)
      do iter=1,max_iter
         call simplex_projection(base+multiplier*q,w)
         if (.not. any(w>0)) return
         residual = dot_product(w,q)
         offset = sum(q,mask=w>0)/count(w>0)
         slope = sum((q-offset)**2,mask=w>0)
         if (abs(residual) <= tol) then
            ok = .true.
            return
         end if
         call next_multiplier(multiplier,residual,slope,lo,hi)
      end do
   end subroutine match_charge

   subroutine next_multiplier(x,f,slope,lo,hi)
      ! Exact Newton step on an unchanged active set. Across breakpoints
      ! bracket the root by doubling, then bisect if Newton leaves it.
      real(qp), intent(inout) :: x,lo,hi
      real(qp), intent(in) :: f,slope
      real(qp) :: trial
      if (f<0) then
         lo = x
      else
         hi = x
      end if
      if (slope > epsilon(x)) then
         trial = x - f/slope
         if (trial>lo .and. trial<hi) then
            x = trial
            return
         end if
      end if
      if (lo == -huge(lo) .or. hi == huge(hi)) then
         x = x - sign(max(1.0_qp,abs(x)),f)
      else
         x = (lo+hi)/2
      end if
   end subroutine next_multiplier

   subroutine simplex_projection(values,w)
      ! Projection onto sum(w)=1, w>=0. Removing a non-positive component
      ! can only increase the threshold, so no removed index can reenter.
      real(qp), intent(in) :: values(:)
      real(qp), intent(out) :: w(:)
      real(qp) :: shifted(size(w)),threshold
      logical :: keep(size(w))
      integer :: n
      shifted = values-maxval(values)
      keep = shifted > -1
      do
         n = count(keep)
         threshold = (sum(shifted,mask=keep)-1)/n
         keep = keep .and. shifted > threshold
         if (count(keep) == n) exit
      end do
      w = max(0.0_qp,shifted-threshold)
   end subroutine simplex_projection
end module composition_projection
