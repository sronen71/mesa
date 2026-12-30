      ! Short-restart diagnostic. One star per process, independent OpenMP
      ! columns, full species and all diffusive couplings on every mesh.
      real(dp), allocatable :: cool_state(:,:), held(:,:)
      integer, allocatable :: cool_code(:)
      character(16) :: cool_mode = ''
      integer :: cool_step = -1
      logical :: cool_enabled = .false., carry = .false., checking = .false.

      contains

      subroutine start_cool(s,nzlo,nzhi)
         type(star_info), pointer :: s
         integer, intent(in) :: nzlo,nzhi
         if (cool_mode == '') then
            call get_environment_variable('COOL_MODE',cool_mode)
            select case(cool_mode)
            case('control','audit','trial','check','carry','hold')
               carry = cool_mode == 'check' .or. cool_mode == 'carry' .or. cool_mode == 'hold'
               checking = cool_mode == 'audit' .or. cool_mode == 'check'
            case default
               error stop 'select COOL_MODE'
            end select
         end if
         cool_enabled = cool_mode /= 'control' .and. nzlo == 1 .and. nzhi == s%nz .and. &
            s%op_split_burn .and. s%op_split_burn_fast .and. s%dt > 0d0 .and. .not. s%doing_relax
         if (.not. cool_enabled) return
         if (allocated(cool_code)) then
            if (size(cool_code) /= s%nz .or. size(cool_state,1) /= s%species+6) then
               deallocate(cool_code,cool_state)
               if (allocated(held)) deallocate(held)
               cool_step = -1
            end if
         end if
         if (.not. allocated(cool_code)) then
            allocate(cool_code(s%nz),cool_state(s%species+6,s%nz))
            if (cool_mode == 'hold') allocate(held(2+s%species+size(s%eps_nuc_categories,1),s%nz))
            cool_state(1,:) = 0d0
         end if
         if (.not. carry .and. cool_step /= s%model_number) cool_state(1,:) = 0d0
         cool_step = s%model_number
         cool_code = -1
      end subroutine start_cool

      logical function inert(s,k)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         real(dp) :: tol
         inert=.false.
         if (s%T(k) >= s%op_split_burn_min_T) return
         ! The step-local rule always refreshes at verification. The
         ! separate carry experiment also uses the predicted inactive set
         ! during verification, with a full-network audit on a control run.
         if (.not. carry .and. s%doing_struct_burn_mix .and. s%solver_iter > 0) return
         associate(a=>cool_state(:,k))
            if (a(1) < s%dt) return
            if (a(2) /= s%m(k) .or. a(3) /= s%dm(k)) return
            tol = s%op_split_burn_eps
            if (max(abs(a(4)-s%lnT(k)),abs(a(5)-s%lnd(k))) > tol) return
            if (abs(a(6)-s%eta(k)) > tol*max(1d0,abs(a(6)))) return
            if (any(abs(a(7:)-s%xa(:s%species,k)) > tol*(abs(a(7:))+s%op_split_burn_odescal))) return
            ! Charge an entire interval even for multiple evaluations on
            ! a single step and for failed attempts. Never reset on a skip.
            if (carry) a(1) = a(1)-s%dt
            inert=.true.
         end associate
      end function inert

      subroutine observe_cool(s,k,would_skip)
         use const_def, only: avo
         type(star_info), pointer :: s
         integer, intent(in) :: k
         logical, intent(in) :: would_skip
         real(dp) :: scale, flow, heat, cvt,activity
         integer :: nr
         nr=s%num_reactions
         if (s%T(k) >= s%op_split_burn_min_T) then
            cool_state(1,k)=0d0
            return
         end if
         ! Bound a single species' absolute molar flow with four times the
         ! sum of all reaction counts. No forward / reverse cancellation.
         scale=s%op_split_burn_eps*s%op_split_burn_odescal
         flow=4d0*(s%dt/avo)*sum(abs(s%screened_rate(:nr,k)))
         heat=s%dt*(sum(abs(s%eps_nuc_rate(:nr,k)))+sum(abs(s%eps_neu_rate(:nr,k))))
         cvt=abs(s%Cv(k)*s%T(k))
         if (cvt > 0d0 .and. flow <= scale .and. heat <= scale*cvt) then
            cool_code(k)=merge(2,1,would_skip)
            ! The audit keeps the prediction point on a prospective skip.
            if (would_skip) return
            cool_state(1:6,k)=[s%dt,s%m(k),s%dm(k),s%lnT(k),s%lnd(k),s%eta(k)]
            cool_state(7:,k)=s%xa(:s%species,k)
            if (allocated(held)) then
               held(:,k)=[s%eps_nuc(k),s%eps_nuc_neu_total(k),s%dxdt_nuc(:,k),s%eps_nuc_categories(:,k)]
            end if
            if (carry) then
               ! Convert the observed flow to a cumulative time budget.
               ! Re-measure on expiry, drift, or a change of mass cell.
               activity=max(flow,heat/cvt)
               cool_state(1,k)=s%dt*scale/max(activity,tiny(1d0)*max(1d0,s%dt))
            end if
         else
            cool_code(k)=merge(3,0,would_skip)
            cool_state(1,k)=0d0
         end if
      end subroutine observe_cool

      logical function can_reuse_split_rates(s)
