! Read one immutable Newton matrix and the original BCYCLIC correction.
! The serial Thomas comparison uses the measured shape of each lower block.
program replay_blocks
   use const_def, only: dp, i8
   use star_block_solver, only: block_solve
   use star_chem_groups, only: chemistry_plan, find_groups
   use star_def, only: star_info
   use star_bcyclic, only: bcyclic_factor, bcyclic_solve, clear_storage
   implicit none
#ifdef COMPARE_SPARSE
   interface
      integer(c_int) function sparse_replay(method,n,nz,a,d,c,b,x,stats) bind(C)
         use iso_c_binding, only: c_int, c_double
         integer(c_int), value :: method, n, nz
         real(c_double), intent(in) :: a(*), d(*), c(*), b(*)
         real(c_double), intent(out) :: x(*), stats(7)
      end function
   end interface
   real(dp) :: stats(7)
#endif
   integer, parameter :: hp = selected_real_kind(18)
   integer :: n, nz, h, model, rep, info, fd, k, repeats, mixed
   integer(i8) :: t0,t1,hz
   real(dp) :: cpu0,cpu1
   real(dp), allocatable, target :: a(:,:,:),d(:,:,:),c(:,:,:),b(:,:),x(:,:),ref(:,:),l(:,:,:),u(:,:,:),diag(:,:,:)
   real(dp), pointer :: row_scale(:), col_scale(:)
   integer, pointer :: pivots(:)
   type(star_info), pointer :: star
   logical, allocatable :: is_local(:)
   type(chemistry_plan) :: plan
   character(len=512) :: path
   character(len=16) :: method, arg

   call get_command_argument(1,path)
   call get_command_argument(2,method)
   call get_command_argument(3,arg)
   read(arg,*) repeats
   open(newunit=fd,file=path,access='stream',form='unformatted',status='old')
   read(fd) n,nz,h,model
   allocate(a(n,n,nz),d(n,n,nz),c(n,n,nz),b(n,nz),x(n,nz),ref(n,nz),is_local(nz))
   read(fd) a,d,c,b,ref
   close(fd)
   if (method == 'schur' .or. method == 'cyclic') allocate(l(n,n,nz),diag(n,n,nz),u(n,n,nz))
   if (method == 'thomas') allocate(u(n,n,nz))
   if (method == 'cyclic') then
      allocate(star, row_scale(n*nz), col_scale(n*nz), pivots(n*nz))
      star%use_DGESVX_in_bcyclic = .false.
      star%report_min_rcond_from_DGESXV = .false.
      nullify(star%bcyclic_odd_storage)
   end if
   mixed = 0
   do k=2,nz
      if (any(a(h+1:n,h+1:n,k) /= 0d0) .or. any(c(h+1:n,h+1:n,k-1) /= 0d0)) mixed = mixed+1
   end do
   call find_groups(plan,n,nz,h,a,d,c,is_local)
   print '(a,8(1x,i0))', 'MATRIX',model,n,nz,h,mixed,count(is_local),plan%count,count(plan%retained<n)
   call check('bcyclic',ref)
   do rep=0,repeats
      call cpu_time(cpu0)
      call system_clock(t0,hz)
      select case (method)
      case ('schur')
         call block_solve(n,nz,h,a,d,c,b,x,l,diag,u,info)
      case ('thomas')
         call thomas(info)
      case ('cyclic')
         call cyclic(info)
#ifdef COMPARE_SPARSE
      case ('klu','umfpack')
         info = sparse_replay(merge(0,1,method=='klu'),n,nz,a,d,c,b,x,stats)
#endif
      case default
         error stop 'unknown solver or sparse support not compiled'
      end select
      call system_clock(t1)
      call cpu_time(cpu1)
      if (info /= 0) error stop 'failed factorization or residual'
#ifdef COMPARE_SPARSE
      if (method == 'klu' .or. method == 'umfpack') print '(a,7(1x,es17.9))', 'SPARSE',stats
#endif
      print '(a,1x,a,1x,i0,3(1x,es17.9))', 'TRIAL',trim(method),rep,real(t1-t0,dp)/hz,cpu1-cpu0, &
         maxval(abs(x-ref))/max(tiny(1d0),maxval(abs(ref)))
      if (rep == 0 .or. rep == repeats) call check(trim(method),x)
   end do
   if (method == 'cyclic') then
      call clear_storage(star)
      deallocate(star,pivots,row_scale,col_scale)
   end if
contains
   subroutine cyclic(stat)
      integer, intent(out) :: stat
      real(dp), pointer :: low(:), mid(:), high(:), lf(:), df(:), uf(:), rhs(:), sol(:)
      character(nz) :: equed
      low(1:size(a))=>a
      mid(1:size(d))=>d
      high(1:size(c))=>c
      lf(1:size(l))=>l
      df(1:size(diag))=>diag
      uf(1:size(u))=>u
      rhs(1:size(b))=>b
      sol(1:size(x))=>x
      call bcyclic_factor(star,n,nz,low,mid,high,lf,df,uf,pivots,rhs,row_scale,col_scale,equed,1,stat)
      if (stat /= 0) return
      call bcyclic_solve(star,n,nz,low,mid,high,lf,df,uf,pivots,rhs,sol,row_scale,col_scale,equed,1,stat)
   end subroutine

   subroutine thomas(stat)
      integer, intent(out) :: stat
      integer :: i,j,k,piv(n)
      real(dp) :: m(n,n),rhs(n,n+1),scale(n)
      logical :: simple
      do k=1,nz
         m = d(:,:,k)
         rhs(:,1) = b(:,k)
         if (k<nz) rhs(:,2:n+1) = c(:,:,k)
         if (k>1) then
            call dgemv('N',n,n,-1d0,a(1,1,k),n,x(1,k-1),1,1d0,rhs(1,1),1)
            simple = .true.
            do j=1,n
               if (any(a(h+1:j-1,j,k) /= 0d0) .or. any(a(max(h,j)+1:n,j,k) /= 0d0)) simple=.false.
            end do
            if (simple) then
               call dgemm('N','N',h,n,n,-1d0,a(1,1,k),n,u(1,1,k-1),n,1d0,m,n)
               do i=h+1,n
                  scale(i) = a(i,i,k)
               end do
               do j=1,n
                  m(h+1:n,j) = m(h+1:n,j)-scale(h+1:n)*u(h+1:n,j,k-1)
               end do
            else
               call dgemm('N','N',n,n,n,-1d0,a(1,1,k),n,u(1,1,k-1),n,1d0,m,n)
            end if
         end if
         call dgetrf(n,n,m,n,piv,stat)
         if (stat /= 0) return
         call dgetrs('N',n,merge(n+1,1,k<nz),m,n,piv,rhs,n,stat)
         if (stat /= 0) return
         if (k<nz) u(:,:,k) = rhs(:,2:n+1)
         x(:,k) = rhs(:,1)
      end do
      do k=nz-1,1,-1
         call dgemv('N',n,n,-1d0,u(1,1,k),n,x(1,k+1),1,1d0,x(1,k),1)
      end do
   end subroutine thomas

   subroutine check(label,y)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      character(*), intent(in) :: label
      real(dp), intent(in) :: y(n,nz)
      integer :: j,k
      real(hp) :: r(n),s(n),term(n),big,scaled
      big=0
      scaled=0
      if (.not. all(ieee_is_finite(y))) error stop 'nonfinite solution'
      !$omp parallel do private(j,r,s,term) reduction(max:big,scaled)
      do k=1,nz
         r = -real(b(:,k),hp)
         s = abs(r)
         do j=1,n
            term = real(d(:,j,k),hp)*real(y(j,k),hp)
            r = r+term
            s = s+abs(term)
            if (k>1) then
               term = real(a(:,j,k),hp)*real(y(j,k-1),hp)
               r = r+term
               s = s+abs(term)
            end if
            if (k<nz) then
               term = real(c(:,j,k),hp)*real(y(j,k+1),hp)
               r = r+term
               s = s+abs(term)
            end if
         end do
         big = max(big,maxval(abs(r)))
         scaled = max(scaled,maxval(abs(r)/(1+s)))
      end do
      !$omp end parallel do
      print '(a,1x,a,2(1x,es17.9))','RESIDUAL',label,big,scaled
      if (label == 'schur' .or. label == 'klu' .or. label == 'umfpack') then
         if (.not. (scaled <= 128*n*epsilon(1d0))) error stop 'excessive new residual'
      end if
   end subroutine check
end program replay_blocks
