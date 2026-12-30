program test_split_mixing
   use split_mixing, only: mixed_center
   use const_def, only: dp
   implicit none
   real(dp) :: value
   logical :: ok

   call mixed_center(1d0,[0d0],[4d0],[0.3d0],value,ok)
   call check(0.3d0)
   ! Two cells with masses 2 and 1. Delta X decays by 1/(1+3/2).
   call mixed_center(1d0,[0d0,1d0],[2d0,1d0],[1d0,0d0],value,ok)
   call check(0.4d0)
   ! Manufactured implicit solution [0.5,0.4,0.3], with mass [2,1,4].
   call mixed_center(0.5d0,[0d0,2d0,4d0],[2d0,1d0,4d0],[0.55d0,0.5d0,0.25d0],value,ok)
   call check(0.3d0)
   call mixed_center(1d0,[0d0,1d25,2d25],[2d0,1d0,4d0],[0.5d0,0.3d0,0.1d0],value,ok)
   call check(1.7d0/7d0)
   call mixed_center(1d0,[0d0,1d25,0d0],[2d0,1d0,4d0],[0.5d0,0.3d0,0.1d0],value,ok)
   call check(0.1d0)
   call mixed_center(1d0,[1d0],[1d0],[0.3d0],value,ok)
   if (ok) error stop 'unmodeled boundary flux'
   call mixed_center(1d0,[0d0],[0d0],[0.3d0],value,ok)
   if (ok) error stop 'zero mass'
   print *, 'implicit center checks passed'
contains
   subroutine check(expected)
      real(dp), intent(in) :: expected
      if (.not. ok .or. abs(value-expected)>16*epsilon(1d0)) error stop 'incorrect mixed center'
   end subroutine check
end program test_split_mixing
