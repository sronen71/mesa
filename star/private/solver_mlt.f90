! A scalar predictor for the luminosity component of a Newton correction.
! It is used only for a convective-to-radiative crossing in standard MLT.
! All equations and derivatives are evaluated again at the resulting state.
module solver_mlt
   use const_def, only: dp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: predict_gradient
contains
   pure subroutine predict_gradient(rad, ledoux, y, gamma, increment, predicted, changed)
      real(dp), intent(in) :: rad, ledoux, y, gamma, increment
      real(dp), intent(out) :: predicted
      logical, intent(out) :: changed
      real(dp) :: trial, excess, convective, h, slope, relative, g_ratio

      changed = .false.
      trial = rad + increment
      predicted = trial
      if (trial > ledoux .or. rad <= ledoux .or. y <= 0 .or. gamma <= 0) return
      convective = rad - ledoux - y
      if (convective <= 0) return

      ! For fixed thermodynamic inputs, y = (g+g^2)/A^2 and
      ! rad-ledoux = y + a0*g^3/A^2. Recover dy/drad from these values,
      ! without subtracting nearly equal convective flux fractions.
      h = (1 + 2*gamma)/(1 + gamma)
      slope = h*y/(h*y + 3*convective)
      excess = y + slope*increment
      if (excess <= 0) then
         predicted = ledoux + excess
      else
         ! Invert y(g) for g_new/g and scale the convective flux by its
         ! cube. Rationalize the root to remain accurate as g_new -> 0.
         relative = excess/y
         g_ratio = 2*relative*(1+gamma)/(1+sqrt(1+4*relative*gamma*(1+gamma)))
         predicted = ledoux + excess + convective*g_ratio**3
      end if
      ! The correction can only shorten motion along the original direction.
      changed = ieee_is_finite(predicted) .and. predicted > trial .and. predicted < rad
      if (.not. changed) predicted = trial
   end subroutine predict_gradient
end module solver_mlt
