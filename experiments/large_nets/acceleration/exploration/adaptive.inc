      ! For one short restart of one star on a fixed reaction network.
      ! Only accepted states update the estimators.
      ! xa_start is already post-burn on an operator-split step. Sample
      ! the remeshed state before the burn instead, also on each retry.
      subroutine store_state(id, dt, res)
         integer, intent(in) :: id
         real(dp), intent(in) :: dt
         integer, intent(out) :: res
         type(star_info), pointer :: s
         integer :: ierr
         character(16) :: strategy
         call star_ptr(id,s,ierr)
         if (ierr /= 0) error stop 'invalid star id'
         call get_environment_variable('GRID_STRATEGY',strategy)
         if (strategy /= 'space') then
            if (allocated(pre_burn)) deallocate(pre_burn)
            allocate(pre_burn(2+s%species,s%nz))
            pre_burn(1,:) = s%lnT(1:s%nz)
            pre_burn(2,:) = s%lnd(1:s%nz)
            pre_burn(3:,:) = s%xa(1:s%species,1:s%nz)
         end if
         res = keep_going
      end subroutine store_state

      subroutine record_sources(s)
         type(star_info), pointer :: s
         integer :: k, j, nz, nx, pad, imax, comp
         real(dp) :: center(s%nz), defect(s%nz), fac(s%nz), tol, w, err, next_dt
         real(dp), allocatable :: rate(:,:), field(:,:)
         logical :: protect(s%nz)
         character(16) :: strategy
         call get_environment_variable('GRID_STRATEGY',strategy)
         if (strategy /= 'time' .and. strategy /= 'space' .and. strategy /= 'both' .and. strategy /= 'max') error stop 'GRID_STRATEGY'
         nz = s%nz
         nx = s%species
         center = s%m(1:nz) - s%dm(1:nz)/2
         tol = s%varcontrol_target
         if (tol <= 0d0 .or. s%dt <= 0d0) error stop 'bad adaptive grid inputs'
         if (strategy /= 'space') then
            allocate(rate(nx+2,nz))
            rate(1,:) = (s%lnT(1:nz)-pre_burn(1,:))/s%dt
            rate(2,:) = (s%lnd(1:nz)-pre_burn(2,:))/s%dt
            rate(3:,:) = (s%xa(1:nx,1:nz)-pre_burn(3:,:))/s%dt
            ! Secant curvature from two accepted steps. Interpolate the
            ! previous slopes at current cell centers in enclosed mass.
            if (allocated(prev_mass)) then
               if (size(prev_rates,1) /= nx+2) error stop 'network changed'
               j = 1
               imax = 1
               comp = 1
               do k=1,nz
                  do while (j < size(prev_mass)-1)
                     if (center(k) >= prev_mass(j+1)) exit
                     j = j+1
                  end do
                  w = max(0d0,min(1d0,(center(k)-prev_mass(j+1))/(prev_mass(j)-prev_mass(j+1))))
                  block
                     real(dp) :: delta(nx+2)
                     delta = abs(rate(:,k)-w*prev_rates(:,j)-(1d0-w)*prev_rates(:,j+1))
                     defect(k) = maxval(delta)
                     if (defect(k) > defect(imax) .or. k == 1) then
                        imax = k
                        comp = maxloc(delta,dim=1)
                     end if
                  end block
               end do
               ! Backward Euler local defect about |y''| h^2/2. This can
               ! only tighten the ordinary MESA proposal and all its limits.
               ! Compare the strict pointwise test to a mass-weighted
               ! integral of the worst variable in each zone.
               err = dot_product(defect,s%dm(1:nz))/sum(s%dm(1:nz))
               write(*,'(a,3(1x,i0),4(1x,es23.15e3))') 'WORST',s%model_number,imax,comp, &
                     center(imax)/msun,s%dm(imax)/msun,defect(imax),err
               if (strategy == 'max') err = defect(imax)
               next_dt = s%dt_next
               if (err > 0d0) s%dt_next = min(next_dt,sqrt(tol*(prev_dt+s%dt)/err))
               write(*,'(a,1x,i0,3(1x,es23.15e3))') 'CURVATURE',s%model_number,err,next_dt,s%dt_next
            end if
            call move_alloc(rate,prev_rates)
            prev_mass = center
            prev_dt = s%dt
         end if
         if (strategy == 'time' .or. strategy == 'max') return
         ! Remove one center and reconstruct its values from its two
         ! neighbors. Use absolute abundance errors and fractional thermal
         ! errors, including the energy added or lost during this step.
         allocate(field(nx+6,nz))
         field(1,:) = s%lnT(1:nz)
         field(2,:) = s%lnd(1:nz)
         field(3,:) = s%lnPeos(1:nz)
         field(4,:) = s%ye(1:nz)
         field(5,:) = s%dt*s%eps_nuc(1:nz)/max(abs(s%energy(1:nz)),tiny(1d0))
         field(6,:) = s%dt*(s%eps_nuc_neu_total(1:nz)+s%non_nuc_neu(1:nz))/max(abs(s%energy(1:nz)),tiny(1d0))
         field(7:,:) = s%xa(1:nx,1:nz)
         protect = abs(s%v_div_csound(1:nz)) >= 1d0
         protect(1) = .true.
         protect(nz) = .true.
         do k=1,nz-1
            if (s%mixing_type(k) /= s%mixing_type(k+1) .or. &
                  maxval(abs(field(7:,k)-field(7:,k+1))) > tol) protect(k:k+1) = .true.
         end do
         defect = tol
         do k=2,nz-1
            w = (center(k)-center(k+1))/(center(k-1)-center(k+1))
            defect(k) = maxval(abs(field(:,k)-w*field(:,k-1)-(1d0-w)*field(:,k+1)))
         end do
         ! Interpolation error scales as spacing squared. Limit a change
         ! to one refinement level and preserve boundaries during smoothing.
         fac = max(0.5d0,sqrt(tol/max(defect,tol/4)))
         where (protect) fac = 0.5d0
         pad = max(0,2*min(3,s%mesh_delta_coeff_factor_smooth_iters)-1)
         if (allocated(source_inner)) deallocate(source_inner,source_outer,resolution)
         n_ranges = nz
         allocate(source_inner(nz),source_outer(nz),resolution(nz))
         source_outer = s%m(1:nz)
         source_inner = s%m(1:nz)-s%dm(1:nz)
         do k=1,nz
            resolution(k) = minval(fac(max(1,k-pad):min(nz,k+pad)))
         end do
         write(*,'(a,4(1x,i0))') 'GRID',s%model_number,nz,count(resolution<1d0),count(resolution>1d0)
      end subroutine record_sources

      subroutine refine_front(id,ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type(star_info), pointer :: s
         real(dp) :: left, right, travel, center, factor
         integer :: k,j
         call star_ptr(id,s,ierr)
         if (ierr /= 0 .or. n_ranges == 0) return
         if (have_peak) then
            travel = s%dt*dm_dt
            left = peak_left+min(0d0,travel)
            right = peak_right+max(0d0,travel)
         end if
         j = 1
         do k=1,s%nz
            center = s%m(k)-s%dm(k)/2
            do while (j <= n_ranges)
               if (center >= source_inner(j)) exit
               j = j+1
            end do
            factor = 1d0
            if (j <= n_ranges) then
               if (center <= source_outer(j)) factor = resolution(j)
            end if
            if (have_peak) then
               if (s%m(k) >= left .and. s%m(k)-s%dm(k) <= right) factor = 0.5d0
            end if
            s%mesh_delta_coeff_factor(k) = factor*s%mesh_delta_coeff_factor(k)
         end do
      end subroutine refine_front
