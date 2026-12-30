! Run from the instrumented stellar driver just before the first step.
! The star is read-only here. Each burn starts with the original composition.
subroutine replay_zones(id)
   use const_def, only: dp, i8, ln10, Qconv
   use star_def, only: star_info
   use star_lib, only: star_ptr
   use chem_def, only: chem_isos, num_categories
   use chem_lib, only: get_Q
   use rates_def, only: std_reaction_Qs, std_reaction_neuQs
   use net, only: get_screening_mode
   use struct_burn_mix, only: do_burn
   use net_def, only: net_burn_options, net_burn_stats
   use net_lib, only: net_1_zone_burn
   implicit none
   integer, intent(in) :: id
   type(star_info), pointer :: s
   integer :: fd, io, ierr, i, k, cell, n, repeats, mode, screen, cid
   real(dp), allocatable :: charge(:), q(:), initial(:,:)
   real(dp) :: dt, eps, odescal, cpu0, cpu1
   integer(i8) :: start, end_tick, frequency
   logical :: requested

   inquire(file='zones.in', exist=requested)
   if (.not. requested) return
   call star_ptr(id, s, ierr)
   if (ierr /= 0) error stop 'star_ptr'
   n = s% species
   screen = get_screening_mode(s, ierr)
   if (ierr /= 0) error stop 'screening'
   allocate(charge(n), q(n))
   open(newunit=fd, file='initial.data', status='replace')
   write(fd,*) s% model_number, s% nz, n, s% num_reactions, size(s% rate_factors)
   do i=1, n
      cid = s% chem_id(i)
      if (cid <= 0) error stop 'unknown isotope'
      charge(i) = real(chem_isos% Z(cid),dp)/chem_isos% Z_plus_N(cid)
      q(i) = Qconv*get_Q(chem_isos,cid)/chem_isos% Z_plus_N(cid)
      write(fd,'(a,2(1x,es25.16e3))') trim(chem_isos% name(cid)), charge(i), q(i)
   end do
   do k=1, s% nz
      write(fd,'(i0,*(1x,es25.16e3))') k, s% dm(k), s% T(k), s% rho(k), s% xa(:,k)
   end do
   close(fd)
   call write_network_descriptor()

   open(newunit=fd, file='zones.in', status='old')
   open(newunit=io, file='burns.data', status='replace')
   do
      read(fd,*,end=10) cell, dt, eps, odescal, mode, repeats
      if (cell < 0 .or. cell > s% nz .or. dt <= 0d0 .or. repeats < 1) error stop 'bad zone request'
      call cpu_time(cpu0)
      call system_clock(start, frequency)
      if (mode == 99) then
         call replay_split(cell)
         cycle
      end if
      if (cell == 0) then
         ! Include every zone above the split temperature, even off-center.
         !$omp parallel do schedule(dynamic)
         do k=s% nz,1,-1
            if (s% T(k) >= s% op_split_burn_min_T) call burn(k)
         end do
         !$omp end parallel do
      else
         call burn(cell)
      end if
      flush(io)
      call system_clock(end_tick)
      call cpu_time(cpu1)
      write(*,'(a,3(1x,i0),5(1x,es25.16e3))') 'BATCH', cell, mode, repeats, dt, eps, odescal, &
         real(end_tick-start,dp)/frequency, cpu1-cpu0
   end do
10 close(fd)
   close(io)
   stop
contains
   subroutine write_network_descriptor()
      ! Only geometry, nuclear constants and controls. Stellar state,
      ! rate coefficients and the current timestep are provided at run time.
      use const_def, only: pi, pi2, pi4, qe, kerg, amu, hbar
      use rates_def, only: reaction_inputs, reaction_outputs, reaction_screening_info, &
            reaction_name, reaction_ye_rho_exponents
      use net_def, only: Net_General_Info, get_net_ptr
      type(Net_General_Info), pointer :: g
      integer :: fd, j, i, r, v(6), z(3), u(8), w, weak, status
      call get_net_ptr(s% net_handle,g,status)
      if (status /= 0) error stop 'network descriptor'
      if (g% doing_approx21) return
      open(newunit=fd, file='reactions.txt', status='replace')
      write(fd,*) n, g% num_reactions, g% num_wk_reactions, screen, g% use_3a_fl87
      write(fd,'(*(es26.17e3,1x))') pi, pi2, pi4, qe, kerg, amu, hbar, Qconv, &
         s% op_split_burn_eps, s% op_split_burn_odescal, 0d0
      do i=1,n
         j=g% chem_id(i)
         write(fd,'(3(i0,1x),a)') i, int(chem_isos% Z(j)), int(chem_isos% Z_plus_N(j)), trim(chem_isos% name(j))
      end do
      do i=1,g% num_reactions
         r=g% reaction_id(i)
         v=reaction_inputs(:,r)
         u=reaction_outputs(:,r)
         z=reaction_screening_info(:,r)
         do j=2,6,2
            if (v(j)>0) v(j)=g% net_iso(v(j))
         end do
         do j=2,8,2
            if (u(j)>0) u(j)=g% net_iso(u(j))
         end do
         do j=1,3
            if (z(j)>0) then
               z(j)=int(chem_isos% Z(z(j)))
            else
               z(j)=-1
            end if
         end do
         weak=0
         w=g% weak_reaction_index(i)
         if (w>0) then
            if (g% weaklib_ids(w)>0) weak=w
         end if
         write(fd,'(22(i0,1x),a)') i,g% reaction_reaclib_kind(i),weak,reaction_ye_rho_exponents(1,r), &
            z,v,u,reaction_ye_rho_exponents(2,r),trim(reaction_name(r))
      end do
      close(fd)
   end subroutine write_network_descriptor

   subroutine replay_split(zone)
      ! Exercise the actual stellar burn entry point with EOS updates and
      ! endpoint checks. Mode 99 requests the entire sweep. Restore the
      ! initial composition before each repetition and time only do_burn.
      integer, intent(in) :: zone
      integer :: k
      if (zone /= 0 .or. .not. s% op_split_burn) error stop 'whole split sweep required'
      if (.not. allocated(initial)) initial=s% xa(1:n,1:s% nz)
      s% T_start(1:s% nz)=s% T(1:s% nz)
      s% v_start(1:s% nz)=s% v(1:s% nz)
      s% do_burn=.true.
      s% doing_struct_burn_mix=.true.
      s% dt=dt
      s% op_split_burn_eps=eps
      s% op_split_burn_odescal=odescal
      s% xa(1:n,1:s% nz)=initial
      call cpu_time(cpu0)
      call system_clock(start,frequency)
      ierr=do_burn(s,dt)
      call system_clock(end_tick)
      call cpu_time(cpu1)
      if (ierr /= 0) error stop 'do_burn failed'
      do k=1,s% nz
         if (s% T_start(k)<s% op_split_burn_min_T) cycle
         write(io,'(10(i0,1x),*(es25.16e3,1x))') k,mode,repeats,0,s% burn_num_iters(k),0,0,0,0,0,dt,eps,odescal, &
            0d0,s% burn_avg_epsnuc(k),s% eps_nuc_neu_total(k),dot_product(charge,s% xa(:n,k)),sum(s% xa(:n,k)), &
            0d0,0d0,minval(s% xa(:n,k)),s% xa(:n,k)
      end do
      flush(io)
      write(*,'(a,3(1x,i0),5(1x,es25.16e3))') 'BATCH',zone,mode,repeats,dt,eps,odescal, &
         real(end_tick-start,dp)/frequency,cpu1-cpu0
   end subroutine replay_split

   subroutine burn(k)
      integer, intent(in) :: k
      type(net_burn_options) :: opts
      type(net_burn_stats) :: stats
      integer :: nfcn, njac, nstep, nok, nbad, ierr, j
      integer(i8) :: t0, t1, hz
      real(dp), target :: logT(4), logRho(4), eta(4)
      real(dp), pointer :: t(:), r(:), e(:), times(:), source(:)
      real(dp) :: x(n), y(n), heat, loss, categories(num_categories)
      t => logT
      r => logRho
      e => eta
      nullify(times, source)
      opts% conservative = btest(mode, 0)
      opts% use_original_start = btest(mode, 5)
      opts% use_lapack = btest(mode, 1)
      opts% combined_derivs = btest(mode, 2)
      opts% eta_only = btest(mode, 3)
      opts% cache_rates = btest(mode, 4)
      opts% compensated = btest(mode, 6)
      do j=1, repeats
         t(1) = s% lnT(k)/ln10
         r(1) = s% lnd(k)/ln10
         e(1) = s% eta(k)
         x = s% xa(:,k)
         y = x
         categories = 0d0
         call system_clock(t0, hz)
         call net_1_zone_burn(s% net_handle, s% eos_handle, n, s% num_reactions, 0d0, dt, x, &
            1, times, t, r, e, source, s% rate_factors, s% weak_rate_factor, &
            std_reaction_Qs, std_reaction_neuQs, screen, 0d0, s% burn_steps_hard_limit, eps, odescal, &
            .false., .false., .false., finish, y, categories, heat, loss, nfcn, njac, nstep, nok, nbad, ierr, opts, stats)
         call system_clock(t1)
         if (ierr /= 0 .or. nstep /= nok + nbad) error stop 'incomplete burn'
         !$omp critical(burn_trace)
         write(io,'(10(i0,1x),*(es25.16e3,1x))') k, mode, j, nstep, nok, nbad, nfcn, njac, &
            stats% factorizations, stats% reductions, dt, eps, odescal, real(t1-t0,dp)/hz, &
            heat, loss, dot_product(charge,y), sum(y), stats% first_step, stats% lu_seconds, minval(y), y
         !$omp end critical(burn_trace)
      end do
   end subroutine burn

   subroutine finish(nstp, time, y, ierr)
      integer, intent(in) :: nstp
      real(dp), intent(in) :: time, y(:)
      integer, intent(out) :: ierr
      ierr = 0
   end subroutine finish
end subroutine replay_zones
