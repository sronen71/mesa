      ! Dispatch whole, independent fixed-state burns. A GPU wave and the
      ! CPU workers claim disjoint ranges of one temperature-ordered queue.
      ! Use only the active network and current stellar step.
      subroutine dispatch_burns(s,dt,screening_mode,kmin,skip_burn,variable_T,q,k_bad)
         use stellar_gpu
         use omp_lib, only: omp_get_num_threads,omp_get_wtime,omp_in_parallel,omp_get_max_threads
         type(star_info),pointer :: s
         real(dp),intent(in) :: dt,variable_T
         integer,intent(in) :: screening_mode,kmin
         logical,intent(in) :: skip_burn
         type(burn_queue),intent(out) :: q
         integer,intent(inout) :: k_bad
         character(24) :: requested
         integer :: nz,k,j,i,n,idx,stat,steps,threads,limit,completed
#ifdef MESA_GPU_TRACE
         integer :: fo
#endif
         integer :: workers,ncpu,a,b,ndev
         integer,allocatable :: order(:)
         real(dp) :: heat,seconds,t1,stamp,cost,host_time,share
         real(dp), save :: host_fraction=0d0
         integer, save :: last_workers=-1, last_star=-1
         logical,save :: unavailable=.false.
         logical :: failed
         if (skip_burn .or. omp_in_parallel()) return
         if (unavailable) return
         call get_environment_variable('MESA_GPU_MODE',requested)
         select case (requested)
         case ('device')
            q% mode=1
         case ('hybrid')
            q% mode=2
         case default
            return
         end select
         q% t0=omp_get_wtime()
         if (.not.gpu_eligible(s,screening_mode)) return
         nz=s% nz
         allocate(q% zones(nz-kmin+1))
         n=0
         do k=nz,kmin,-1
            if (s% T_start(k)<s% op_split_burn_min_T .or. s% T(k)>=variable_T) cycle
            j=n
            do while(j>0)
               if (s% T(q% zones(j))>=s% T(k)) exit
               q% zones(j+1)=q% zones(j)
               j=j-1
            end do
            n=n+1
            q% zones(j+1)=k
         end do
         if (n==0) return
         if (s% burn_steps_hard_limit<1) return
         q% wave=stellar_gpu_init(n,s% op_split_burn_eps,s% op_split_burn_odescal,dt)
         if (q% wave<1) then
            if (q% wave < -1) unavailable=.true.
            return
         end if
         ! The device and host should both see a representative range of
         ! temperatures. Split each rank interval proportionately, maintaining
         ! decreasing temperature order on both sides. This also starts long
         ! burns first in off-centre shells.
         workers=0
         if (q% mode==2) workers=omp_get_max_threads()-1
         if (last_workers/=workers .or. last_star/=s% id) then
            host_fraction=real(workers,dp)/(q% wave+workers)
            last_workers=workers
            last_star=s% id
         end if
         ! Leave at least one full resident wave on the GPU when possible.
         ncpu=min(max(0,n-q% wave),nint(n*host_fraction))
         ndev=n-ncpu
         allocate(order(n))
         a=0
         b=0
         do i=1,n
            if (nint(real(ncpu,dp)*i/n)>b) then
               b=b+1
               order(ndev+b)=q% zones(i)
            else
               a=a+1
               order(a)=q% zones(i)
            end if
         end do
         q% zones(:n)=order
         q% count=n
         q% cpu=0
         q% launched=0
         q% batches=0
         q% kernel=0d0
         allocate(q% packets(ni,n),q% results(no,n),q% slot(nz),q% done(nz))
         q% done=.false.
         q% slot=0
         q% results=0d0
         q% results(1,:)=-1
         q% startup=omp_get_wtime()-q% t0

         failed=.false.
!$omp parallel do private(k,stat) schedule(dynamic,1) reduction(.or.:failed)
         do i=1,ndev
            k=q% zones(i)
            q% slot(k)=i
            call gpu_prepare(s,k,q% packets(:,i),stat)
            if (stat/=0) failed=.true.
         end do
!$omp end parallel do
         if (failed) then
            write(*,*) 'GPU preparation failed. Integrating this sweep on CPU.'
            deallocate(q% slot)
            return
         end if
         t1=omp_get_wtime()
         q% prep=t1-q% t0-q% startup
         limit=s% burn_steps_hard_limit
         call get_environment_variable('MESA_GPU_LIMIT',requested)
         if (len_trim(requested)>0) then
            read(requested,*,iostat=stat) steps
            if (stat==0) limit=max(1,min(limit,steps))
         end if

         ! All GPU inputs are independent copies. While one thread waits
         ! for completion, the remaining threads integrate separate zones.
         ! The submitting thread rejoins the host queue when the GPU finishes.
         completed=0
         cost=0d0
         host_time=0d0
!$omp parallel if(ncpu>0) private(stamp,k,heat,steps,stat) reduction(+:completed,cost) reduction(max:host_time)
!$omp master
         threads=omp_get_num_threads()
         stat=stellar_gpu_run(ndev,q% packets(:,1),q% results(:,1),limit,seconds)
         if (stat/=0) then
            q% results(1,:ndev)=-1d0
            unavailable=.true.
         else
            q% batches=1
            q% launched=ndev
            q% kernel=seconds
         end if
!$omp end master
!$omp do schedule(dynamic,1)
         do idx=ndev+1,n
            k=q% zones(idx)
            stamp=omp_get_wtime()-t1
            s% max_burn_correction(k)=0
            call burn1_zone(s,k,s% species,variable_T,.false.,screening_mode,dt,steps,heat,.false.,stat)
            if (stat/=0) then
!$omp atomic write
               k_bad=k
               cycle
            end if
            q% results(6,idx)=stamp
            q% results(9,idx)=omp_get_wtime()-t1
            q% results(2,idx)=steps
            cost=cost+q% results(9,idx)-stamp
            host_time=max(host_time,q% results(9,idx))
            s% burn_num_iters(k)=steps
            s% burn_avg_epsnuc(k)=heat
            q% done(k)=.true.
            completed=completed+1
         end do
!$omp end do
!$omp end parallel
         q% cpu=completed
         q% run=omp_get_wtime()-t1
         if (completed>=max(1,threads-1) .and. q% kernel>0 .and. cost>0d0 .and. threads>1) then
            ! The measured worker-seconds per zone avoid over-weighting
            ! stragglers on a partially filled last wave.
            share=real(threads-1,dp)*completed/cost
            host_fraction=share/(share+ndev/q% kernel)
         end if
         if (s% doing_timing) write(*,'(a,3(1x,i0),5(1x,f12.6))') 'GPU_SHARE',threads,ndev,completed,cost,host_time, &
            q% kernel,q% run,host_fraction
#ifdef MESA_GPU_TRACE
         open(newunit=fo,file='queue.log',position='append',status='unknown',action='write')
         do i=1,n
            k=q% zones(i)
            write(fo,'(6(i0,1x),7(es22.14,1x))') s% model_number,i,k,merge(0,1,q% done(k)),nint(q% results(1,i)), &
               nint(q% results(2,i)),dt,s% T(k),s% rho(k),q% results(6,i),q% results(9,i),q% kernel,q% run
         end do
         close(fo)
#endif
      end subroutine dispatch_burns
