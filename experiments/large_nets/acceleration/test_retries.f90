! Exercise the retry policy without integrating a star. In a monotone
! sequence it must return exactly the timestep reached by ordinary retries.
program test_retries
   use const_def, only: dp
   use star_def, only: star_info, keep_going, retry, redo, Tlim_neg_X
   use stellar_retry_test
   implicit none
   real(dp), parameter :: factors(*) = [0.5d0,0.75d0,0.9d0]
   integer :: i, n
   type(star_info), pointer :: s
   type(retry_search) :: search
   allocate(s)
   s%okay_to_remesh=.false.
   s%op_split_burn=.false.
   s%min_timestep_limit=0
   s%x_logical_ctrl(96)=.true.
   do i=1,size(factors)
      s%timestep_factor_for_retries=factors(i)
      do n=0,90
         call simulate(n,.false.)
         call simulate(n,.true.)
      end do
   end do
   s%x_logical_ctrl(96)=.false.
   call simulate(32,.true.)
   s%x_logical_ctrl(96)=.true.
   s%okay_to_remesh=.true.
   call simulate(32,.false.)
   s%okay_to_remesh=.false.
   s%op_split_burn=.true.
   call simulate(32,.false.)
   s%op_split_burn=.false.
   s%timestep_factor_for_retries=0.5d0
   s%min_timestep_limit=scale(1d0,-34)
   call simulate(33,.false.)
   deallocate(s)
   print '(a)', 'retry tests passed'

contains
   subroutine simulate(level, deeper)
      integer, intent(in) :: level
      logical, intent(in) :: deeper
      integer :: j, attempt, k, fail, result
      real(dp) :: ladder(0:255)
      logical :: inactive
      inactive=.not. s%x_logical_ctrl(96) .or. s%okay_to_remesh .or. s%op_split_burn
      ladder(0)=1
      do j=1,ubound(ladder,1)
         ladder(j)=ladder(j-1)*s%timestep_factor_for_retries
      end do
      call begin_search(s,search)
      s%dt=ladder(0)
      do attempt=0,200
         j=findloc(ladder,s%dt,dim=1)-1
         if (j<0 .or. s%dt<=s%min_timestep_limit) error stop 'invalid retry timestep'
         if (inactive .and. j/=attempt) error stop 'unexpected probe'
         fail=1
         if (deeper .and. j>=level/3) fail=2
         if (deeper .and. j>=2*level/3) fail=3
         result=keep_going
         s%why_Tlim=0
         s%retry_message=''
         do k=1,4
            s%num_solver_iterations=k
            if (j<level .and. k==fail) then
               s%why_Tlim=Tlim_neg_X
               s%retry_message='some xa < min_xa_hard_limit'
               result=retry
               exit
            end if
            if (probe_complete(s,k)) then
               result=retry
               exit
            end if
         end do
         call bracket(s,search,result)
         if (result==keep_going) then
            if (j/=level) error stop 'missed first valid timestep'
            return
         end if
         if (result==retry) then
            s%dt=s%dt*s%timestep_factor_for_retries
         else if (result/=redo) then
            error stop 'unexpected result'
         end if
         call choose_next(s,search,keep_going)
      end do
      error stop 'stalled retry search'
   end subroutine
end program test_retries
