! The central row of the implicit composition diffusion solve when every
! connected cell has already been burned separately (no nuclear source).
module split_mixing
   use const_def, only: dp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: mixed_center
contains
   pure subroutine mixed_center(dt, sig, dm, x, value, valid)
      real(dp), intent(in) :: dt, sig(:), dm(:), x(:)
      real(dp), intent(out) :: value
      logical, intent(out) :: valid
      integer :: i, n
      real(dp) :: a, b, diag, w

      n = size(x)
      valid = .false.
      value = 0
      if (n < 1 .or. size(sig) /= n .or. size(dm) /= n) return
      if (.not. ieee_is_finite(dt) .or. dt <= 0) return
      if (.not. all(ieee_is_finite(dm)) .or. .not. all(ieee_is_finite(sig))) return
      if (.not. all(ieee_is_finite(x))) return
      if (sig(1) /= 0 .or. any(sig < 0) .or. any(dm <= 0)) return

      ! In surface-to-center order the equation has coefficients
      ! (-a,1+a+b,-b). After elimination, X_i = value+(1-w)*X_{i+1}.
      ! Propagate w directly to avoid cancellation for rapid diffusion.
      w = 1
      do i=1,n
         a = dt*sig(i)/dm(i)
         b = 0
         if (i < n) b = dt*sig(i+1)/dm(i)
         diag = 1 + a*w
         w = diag/(diag+b)
         value = (x(i)+a*value)/(diag+b)
      end do
      valid = ieee_is_finite(value)
   end subroutine mixed_center
end module split_mixing
