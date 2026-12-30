! Exact reduction of weakly connected components of the abundance equations.
! A group can be solved separately only when its equations over the whole
! mixed region contain no structure variables or species outside the group.
module star_chem_groups
   use const_def, only: dp
   implicit none
   private
   public :: chemistry_plan, find_groups, solve_groups, restore_groups

   ! These cutoffs affect work only. Larger groups stay in the main solve.
   integer, parameter :: group_limit = 8, min_span = 8

   type :: species_group
      integer :: first, last, size, rows(group_limit)
   end type

   type :: chemistry_plan
      integer :: count = 0
      type(species_group), allocatable :: groups(:)
      integer, allocatable :: keep(:,:), retained(:)
      real(dp), allocatable :: solution(:,:)
   end type

contains

   subroutine find_groups(plan,n,nz,h,lower,diag,upper,is_local)
      type(chemistry_plan), intent(out) :: plan
      integer, intent(in) :: n,nz,h
      real(dp), intent(in) :: lower(n,n,nz), diag(n,n,nz), upper(n,n,nz)
      logical, intent(out) :: is_local(nz)
      logical :: linked(0:nz)
      integer :: k,first
      allocate(plan%retained(nz))
      plan%retained = n
      is_local = .false.
      if (h <= 0 .or. h >= n) return
      linked(0) = .false.
      linked(nz) = .false.
      !$omp parallel do
      do k = 1,nz-1
         linked(k) = any(lower(h+1:n,:,k+1) /= 0d0) .or. any(upper(h+1:n,:,k) /= 0d0)
      end do
      !$omp end parallel do
      is_local = .not. (linked(0:nz-1) .or. linked(1:nz))
      if (n-h < 16 .or. nz < min_span) return
      first = 1
      do k = 1,nz
         if (linked(k)) cycle
         if (k-first+1 >= min_span) call analyze(first,k)
         first = k+1
      end do
      if (plan%count > 0) allocate(plan%solution(n,nz))

   contains

      subroutine analyze(lo,hi)
         integer, intent(in) :: lo,hi
         integer :: nc,i,j,k,a,b,queue(n),s,t,idx(n),start
         logical :: coupled(n), adjacent(n,n), visited(n), retain(n), irregular

         ! If even one cell depends on hydro in every species, no group
         ! in this region can be split off.
         if (all(any(diag(h+1:n,1:h,(lo+hi)/2) /= 0d0,dim=2))) return
         coupled = .false.
         adjacent = .false.
         irregular = .false.
         !$omp parallel do reduction(.or.:coupled,adjacent,irregular) private(j)
         do k = lo,hi
            coupled(h+1:n) = coupled(h+1:n) .or. any(diag(h+1:n,1:h,k) /= 0d0,dim=2)
            adjacent(h+1:n,h+1:n) = adjacent(h+1:n,h+1:n) .or. diag(h+1:n,h+1:n,k) /= 0d0
            ! A custom mixing Jacobian may couple different species or
            ! depend on the structure of another zone. Keep it whole.
            do j = 1,n
               if (k > lo) then
                  if (any(lower(h+1:j-1,j,k) /= 0d0) .or. any(lower(max(j,h)+1:n,j,k) /= 0d0)) irregular = .true.
               end if
               if (k < hi) then
                  if (any(upper(h+1:j-1,j,k) /= 0d0) .or. any(upper(max(j,h)+1:n,j,k) /= 0d0)) irregular = .true.
               end if
            end do
         end do
         !$omp end parallel do
         if (irregular) return

         ! Walk the undirected union of all local reaction Jacobians.
         visited = .false.
         retain = .true.
         start = plan%count
         do i=h+1,n
            if (visited(i)) cycle
            s = 1
            t = 1
            queue(1) = i
            visited(i) = .true.
            do while (s <= t)
               a = queue(s)
               s = s+1
               do b = h+1,n
                  if (visited(b)) cycle
                  if (.not. (adjacent(a,b) .or. adjacent(b,a))) cycle
                  t = t+1
                  queue(t) = b
                  visited(b) = .true.
               end do
            end do
            if (t > group_limit .or. any(coupled(queue(1:t)))) cycle
            if (.not. allocated(plan%groups)) allocate(plan%groups((n-h)*(nz/min_span)))
            plan%count = plan%count+1
            associate (g => plan%groups(plan%count))
               g%first = lo
               g%last = hi
               g%size = t
               g%rows(1:t) = queue(1:t)
            end associate
            retain(queue(1:t)) = .false.
         end do
         if (count(.not. retain) < (n-h)/4) then
            plan%count = start
            return
         end if

         if (.not. allocated(plan%keep)) then
            allocate(plan%keep(n,nz))
            do k=1,nz
               plan%keep(:,k) = [(i,i=1,n)]
            end do
         end if
         nc = count(retain)
         idx(1:nc) = pack([(i,i=1,n)],retain)
         do k = lo,hi
            plan%retained(k) = nc
            plan%keep(1:nc,k) = idx(1:nc)
         end do
      end subroutine analyze
   end subroutine find_groups

   subroutine solve_groups(plan,n,nz,h,lower,diag,upper,y,ierr)
      type(chemistry_plan), intent(inout) :: plan
      integer, intent(in) :: n,nz,h
      real(dp), intent(in) :: lower(n,n,nz), diag(n,n,nz), upper(n,n,nz)
      real(dp), intent(inout) :: y(n,nz)
      integer, intent(out) :: ierr
      integer :: i,k,m,stat

      ierr = 0
      if (plan%count == 0) return
      plan%solution = 0d0
      !$omp parallel do schedule(dynamic) private(stat) reduction(max:ierr)
      do i = 1, plan%count
         call solve_band(plan%groups(i),stat)
         ierr = max(ierr,abs(stat))
      end do
      !$omp end parallel do
      if (ierr /= 0) return

      ! Their columns can still enter the neighboring hydro equations.
      ! Subtract these contributions before the coupled solve.
      !$omp parallel do private(m)
      do k = 1,nz
         m = plan%retained(k)
         if (m < n) then
            y(1:m,k) = y(plan%keep(1:m,k),k)
            call dgemv('N',h,n,-1d0,diag(1,1,k),n,plan%solution(1,k),1,1d0,y(1,k),1)
         end if
         if (k > 1) then
            if (plan%retained(k-1) < n) call dgemv('N',h,n,-1d0,lower(1,1,k),n,plan%solution(1,k-1),1,1d0,y(1,k),1)
         end if
         if (k < nz) then
            if (plan%retained(k+1) < n) call dgemv('N',h,n,-1d0,upper(1,1,k),n,plan%solution(1,k+1),1,1d0,y(1,k),1)
         end if
      end do
      !$omp end parallel do

   contains
      subroutine solve_band(g,info)
         type(species_group), intent(in) :: g
         integer, intent(out) :: info
         real(dp), allocatable :: ab(:,:),b(:)
         integer, allocatable :: piv(:)
         integer :: k,i,j,m,num,col,r

         ! Zone-major ordering with diagonal inter-zone links gives half
         ! bandwidth m. Use LAPACK partial pivoting, including across zones.
         m = g%size
         num = m*(g%last-g%first+1)
         allocate(ab(3*m+1,num),b(num),piv(num))
         ab = 0d0
         do k = g%first,g%last
            do j = 1,m
               col = (k-g%first)*m+j
               r = g%rows(j)
               b(col) = y(r,k)
               do i = 1,m
                  ab(2*m+1+i-j,col) = diag(g%rows(i),r,k)
               end do
               if (k > g%first) ab(m+1,col) = upper(r,r,k-1)
               if (k < g%last) ab(3*m+1,col) = lower(r,r,k+1)
            end do
         end do
         call dgbsv(num,m,m,1,ab,3*m+1,piv,b,num,info)
         if (info /= 0) return
         do k = g%first,g%last
            do j = 1,m
               plan%solution(g%rows(j),k) = b((k-g%first)*m+j)
            end do
         end do
      end subroutine solve_band
   end subroutine solve_groups

   subroutine restore_groups(plan,n,nz,x)
      type(chemistry_plan), intent(in) :: plan
      integer, intent(in) :: n,nz
      real(dp), intent(inout) :: x(n,nz)
      real(dp) :: row(n)
      integer :: k,m
      if (plan%count == 0) return
      !$omp parallel do private(m,row)
      do k = 1,nz
         m = plan%retained(k)
         if (m == n) cycle
         row = plan%solution(:,k)
         row(plan%keep(1:m,k)) = x(1:m,k)
         x(:,k) = row
      end do
      !$omp end parallel do
   end subroutine restore_groups
end module star_chem_groups
