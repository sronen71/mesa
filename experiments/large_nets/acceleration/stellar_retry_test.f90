! Search the ordinary discrete retry sequence in the single-star test driver.
! Start only after two consecutive hard negative abundance failures.
! "lower" is the last failed timestep (the lower INDEX on the retry ladder).
! "upper" is the distance from it to a viable trial, if known.
! For a gap of one, always run the complete solver and every acceptance test.
      module stellar_retry_test
         use star_def, only: star_info, retry, redo, keep_going, Tlim_neg_X
         use const_def, only: dp, secyer
         implicit none
         private
         public :: retry_search, probe_complete, begin_search, bracket, choose_next
         logical :: checking = .false., probed = .false.
         integer :: probe_iterations
         real(dp) :: probe_dt, probe_ratio
         type retry_search
            integer :: gap=1, upper=0, depth=0
            logical :: enabled=.true., pending=.false., rewind=.false.
            real(dp) :: lower=0d0, ratio=0d0, next_dt=0d0
         end type
      contains
         subroutine begin_search(s, trial)
            type(star_info), pointer :: s
            type(retry_search), intent(out) :: trial
            trial=retry_search()
            trial%enabled=s%x_logical_ctrl(96)
            checking=.false.
            probed=.false.
         end subroutine

         logical function probe_complete(s, iteration)
            integer, intent(in) :: iteration
            type(star_info), pointer :: s
            probe_complete=.false.
            if (.not. checking) return
            if (iteration/=probe_iterations) return
            ! A tighter MESA limit supersedes the proposed trial.
            if (s%dt/=probe_dt .or. s%timestep_factor_for_retries/=probe_ratio) return
            probed=.true.
            probe_complete=.true.
         end function

         subroutine bracket(s, trial, result)
            type(star_info), pointer :: s
            type(retry_search) :: trial
            integer, intent(inout) :: result
            integer :: i, stride
            real(dp) :: f, h, smaller
            logical :: usable, early
            early=checking .and. result==keep_going
            checking = .false.
            if (.not. trial%enabled) return
            trial%pending = .false.
            trial%rewind = .false.
            f = s%timestep_factor_for_retries
            usable = .not. s%okay_to_remesh .and. .not. s%op_split_burn .and. &
               f>0d0 .and. f<1d0 .and. (trial%lower==0d0 .or. &
               (f==trial%ratio .and. s%dt==trial%next_dt))
            if (.not. usable) then
               if (probed) error stop 'retry probe outside bracket'
               trial%enabled=.false.
               return
            end if
            if ((probed .and. result==retry) .or. early) then
               ! The trial passed the point where previous Newton solves failed.
               ! Discard the probe. Search only between tested rungs.
               trial%upper=trial%gap
               stride=trial%upper/2
               trial%rewind=.true.
               result=redo
            else if (result==retry .and. s%why_Tlim==Tlim_neg_X .and. &
                     s%num_solver_iterations>0 .and. &
                     index(s%retry_message,'some xa < min_xa_hard_limit')==1) then
               ! A failed trial always goes through star_prepare_to_retry.
               ! Never relax a hard limit or accept the probe as a model.
               stride=1
               if (s%num_solver_iterations>trial%depth) then
                  ! A later failure starts a new search at this iteration.
                  trial%depth=s%num_solver_iterations
                  trial%upper=0
               else if (trial%upper>trial%gap) then
                  trial%upper=trial%upper-trial%gap
                  stride=max(1,trial%upper/2)
               else if (trial%lower>0d0 .and. trial%upper==0) then
                  if (trial%gap>=huge(stride)/2) then
                     trial%enabled=.false.
                     return
                  end if
                  stride=2*trial%gap
               else if (trial%upper>0) then
                  trial%enabled=.false.
                  return
               end if
               trial%lower=s%dt
               trial%ratio=f
            else
               trial%enabled=.false.
               return
            end if
            ! Multiply in exactly the same order as MESA. Using f**stride
            ! can change rounding and hence the next nonlinear solve.
            h=trial%lower
            do i=1,stride
               smaller=h*f
               if (smaller<=max(s%min_timestep_limit,0d0) .or. smaller>=h) exit
               h=smaller
            end do
            if (i==1) then
               trial%enabled=.false.
               return
            end if
            trial%gap=i-1
            trial%next_dt=h
            trial%pending=.true.
         end subroutine
         subroutine choose_next(s, trial, result)
            type(star_info), pointer :: s
            type(retry_search) :: trial
            integer, intent(in) :: result
            probed=.false.
            if (.not. trial%pending .or. result/=keep_going) return
            if (.not. trial%rewind .and. s%dt/=trial%lower*trial%ratio) then
               trial%enabled=.false.
               return
            end if
            s%dt=trial%next_dt
            s%time_step=s%dt/secyer
            checking=trial%gap>1
            probe_iterations=trial%depth
            probe_dt=s%dt
            probe_ratio=trial%ratio
            write(*,'(a,2i5,es25.16)') 'BRACKET',trial%gap,trial%upper,s%dt
         end subroutine
      end module
