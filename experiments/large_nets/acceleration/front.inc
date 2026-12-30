      ! Single-star benchmark only. Follow the contiguous half-maximum
      ! region of the strongest positive nuclear source in mass coordinates.
      subroutine record_front(s)
         type(star_info), pointer :: s
         integer :: k, lo, hi
         real(dp) :: center, left, right
         if (s%x_logical_ctrl(100)) call record_sources(s)
         k = maxloc(s%eps_nuc(1:s%nz), dim=1)
         if (s%eps_nuc(k) <= 0d0 .or. k == s%nz) then
            have_peak = .false.
            return
         end if
         lo = k
         hi = k
         do while (lo > 1)
            if (s%eps_nuc(lo-1) < s%eps_nuc(k)/2) exit
            lo = lo-1
         end do
         do while (hi < s%nz)
            if (s%eps_nuc(hi+1) < s%eps_nuc(k)/2) exit
            hi = hi+1
         end do
         center = s%m(k)-s%dm(k)/2
         left = s%m(hi)-s%dm(hi)
         right = s%m(lo)
         dm_dt = 0d0
         ! Do not infer motion between disjoint peaks.
         if (have_peak .and. s%dt > 0d0) then
            if (max(peak_left,left) < min(peak_right,right)) dm_dt = (center-peak_center)/s%dt
         end if
         have_peak = .true.
         peak_left = left
         peak_right = right
         peak_center = center
         write(*,'(a,1x,i0,4(1x,es23.15e3))') 'FRONT',s%model_number,center/msun,(right-left)/msun, &
            dm_dt/msun,dm_dt*s%dt_next/(right-left)
      end subroutine record_front

      ! Burn diagnostics can be reset during initialization of the next
      ! step. Save mass intervals at acceptance, never stale zone numbers.
      subroutine record_sources(s)
         type(star_info), pointer :: s
         integer :: k, nz, radius
         real(dp) :: mass, heat, weak, thermal, variation, jump(s%nz-1)
         logical :: refine(s%nz), flagged(s%nz)

         nz = s%nz
         ! Compare specific source strengths with their mass-weighted means.
         ! The criterion is unchanged when a uniform cell is subdivided.
         mass = sum(s%dm(1:nz))
         heat = dot_product(s%dm(1:nz),abs(s%eps_nuc(1:nz)))/mass
         weak = dot_product(s%dm(1:nz),abs(s%eps_nuc_neu_total(1:nz)))/mass
         thermal = dot_product(s%dm(1:nz),abs(s%non_nuc_neu(1:nz)))/mass
         refine = abs(s%eps_nuc(1:nz)) > heat .or. abs(s%eps_nuc_neu_total(1:nz)) > weak .or. &
            abs(s%non_nuc_neu(1:nz)) > thermal

         if (s%x_logical_ctrl(99)) then
            ! Total variation of the full composition per unit mass.
            do k=1,nz-1
               jump(k) = sum(abs(s%xa(1:s%species,k+1)-s%xa(1:s%species,k)))
            end do
            variation = sum(jump)
            do k=1,nz-1
               if (2*jump(k)*mass > variation*(s%dm(k)+s%dm(k+1))) refine(k:k+1) = .true.
            end do
         end if

         if (s%x_logical_ctrl(98)) then
            ! Never assume the outer layers are quiet. Include sonic flow
            ! and pad each selected interval by the support of MESA's
            ! smoothing stencil. Otherwise smoothing dilutes refinement
            ! at isolated jumps. See adjust_mesh_support:set_delta_gval_max.
            flagged = refine .or. abs(s%v_div_csound(1:nz)) >= 1d0
            radius = max(0,2*min(3,s%mesh_delta_coeff_factor_smooth_iters)-1)
            do k=1,nz
               refine(k) = any(flagged(max(1,k-radius):min(nz,k+radius)))
            end do
         end if

         n_ranges = count(refine)
         if (allocated(source_inner)) deallocate(source_inner,source_outer)
         allocate(source_inner(n_ranges),source_outer(n_ranges))
         source_outer = pack(s%m(1:nz),refine)
         source_inner = pack(s%m(1:nz)-s%dm(1:nz),refine)
         write(*,'(a,3(1x,i0))') 'SOURCES',s%model_number,nz,n_ranges
      end subroutine record_sources

      subroutine refine_front(id,ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type(star_info), pointer :: s
         real(dp) :: left, right, travel, center
         integer :: k, j, refined
         logical :: refine
         call star_ptr(id,s,ierr)
         if (ierr /= 0 .or. (.not. have_peak .and. n_ranges == 0)) return
         if (have_peak) then
            travel = s%dt*dm_dt
            left = peak_left+min(0d0,travel)
            right = peak_right+max(0d0,travel)
         end if
         refined = 0
         j = 1
         do k=1,s%nz
            refine = .false.
            if (have_peak) refine = s%m(k) >= left .and. s%m(k)-s%dm(k) <= right
            center = s%m(k)-s%dm(k)/2
            do while (j <= n_ranges)
               if (center >= source_inner(j)) exit
               j = j+1
            end do
            if (j <= n_ranges) refine = refine .or. center <= source_outer(j)
            if (.not. refine) cycle
            refined = refined+1
            ! Apply the same factor of two used in the uniform refinement.
            s%mesh_delta_coeff_factor(k) = s%mesh_delta_coeff_factor(k)/2
         end do
         write(*,'(a,3(1x,i0))') 'REFINE',s%model_number,s%nz,refined
      end subroutine refine_front
