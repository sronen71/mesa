program test_solver_mlt
   use const_def, only: dp
   use solver_mlt, only: predict_gradient
   implicit none
   logical :: changed
   real(dp) :: predicted

   ! g=2, a0=9/4, A^2=3, y=2, rad-ledoux=8, dy/drad=5/32.
   ! This target is still convective with g_new=1.
   call predict_gradient(8.3d0,0.3d0,2d0,2d0,-128d0/15d0,predicted,changed)
   if (.not. changed .or. abs(predicted-(0.3d0+2d0/3d0+0.75d0)) > 1d-14) &
      error stop 'convective inverse'
   call predict_gradient(8.3d0,0.3d0,2d0,2d0,-16d0,predicted,changed)
   if (.not. changed .or. abs(predicted+0.2d0) > 1d-14) error stop 'radiative inverse'
   call predict_gradient(8.3d0,0.3d0,2d0,2d0,-1d0,predicted,changed)
   if (changed) error stop 'unchanged branch'
   call predict_gradient(0.1d0,0.3d0,-0.2d0,0d0,2d0,predicted,changed)
   if (changed) error stop 'radiative start'
   print *, 'luminosity predictor checks passed'
end program test_solver_mlt
