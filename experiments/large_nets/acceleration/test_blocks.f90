! Regression cases for the stellar solver. All timings use real stars elsewhere.
program test_blocks
   use const_def, only: dp
   use star_block_solver, only: block_solve, try_hydro_step, try_mixing_step
   use star_chem_groups, only: chemistry_plan, find_groups
   implicit none
   integer :: n, k
   integer, allocatable :: seed(:)

   call random_seed(size=n)
   allocate(seed(n))
   seed = [(47*k,k=1,n)]
   call random_seed(put=seed)

   ! Empty edges, odd and even sizes, hydro-only, and arbitrary off-diagonals.
   do k = 1,17
      call test_case(5,k,0,0)
      call test_case(5,k,5,0)
      call test_case(9,k,3,1)
      call test_case(9,k,3,2)
   end do
   ! Sparse local chemistry with repeated row pivots, isolated cells and
   ! full-width intervals whose incoming links can be read in place.
   call test_case(41,18,5,-1)
   call test_case(41,19,5,-2)
   ! Mixed intervals with active and independent species, some adjacent
   ! to a different mixed interval, some adjacent to isolated zones.
   do k = 0,5
      call test_case(35,32+k,4,3)
      call test_case(35,32+k,4,4)
      call test_case(35,32+k,4,5)
   end do
   call test_failure()
   call test_reduced()
   call test_mixing()
   print '(a)', 'stellar block tests passed'

contains

   subroutine test_mixing()
      real(dp) :: lo(3,3,2), diag(3,3,2), up(3,3,2), rhs(3,2), x(3,2), wt(3,2)
      real(dp) :: ml(2), md(2), mu(2), jac(2,2,2), scale(3,2), exact(3,2), dx(2,2)
      logical :: ok, active(2)
      ! Two zones of unequal mass, two species. Only the first zone has
      ! unsplit A -> B burning. The reaction exceeds the diffusion rate.
      ml = [0d0,2d0]
      mu = [1d0,0d0]
      md = -ml-mu
      active = [.true., .false.]
      jac = 0d0
      jac(:,1,1) = [-8d0,8d0]
      jac(1,1,2) = -1d10  ! split zone must ignore this entry
      lo = 0d0
      up = 0d0
      diag = 0d0
      diag(1,1,:) = 2d0
      diag(1,2,:) = 0.3d0
      lo(1,3,2) = -0.4d0
      up(1,3,1) = 0.2d0
      wt = 1d0
      scale(:,1) = [1d0,0.5d0,0.25d0]
      scale(:,2) = [1d0,0.25d0,1d0]
      exact(:,1) = [1d0,0.5d0,-1d0]
      exact(:,2) = [2d0,2d0,-0.5d0]
      dx = exact(2:,:)*scale(2:,:)
      rhs(:,1) = matmul(diag(:,:,1),exact(:,1)) + matmul(up(:,:,1),exact(:,2))
      rhs(:,2) = matmul(diag(:,:,2),exact(:,2)) + matmul(lo(:,:,2),exact(:,1))
      rhs(2:,1) = (-2*dx(:,1)+dx(:,2)+matmul(jac(:,:,1),dx(:,1)))/max(0.4d0,scale(2:,1))
      rhs(2:,2) = (-3*dx(:,2)+2*dx(:,1))/max(0.4d0,scale(2:,2))
      call try_mixing_step(3,2,1,lo,diag,up,rhs,x,wt,scale,1d0,0.4d0,ml,md,mu,jac,active,1d-12,1d-13,ok)
      if (.not. ok .or. maxval(abs(x-exact)) > 1d-12) error stop 'mixing with coupled reactions'
      ! A growing neglected coupling must force a full Newton solve.
      diag(2,1,1) = 1d5
      call try_mixing_step(3,2,1,lo,diag,up,rhs,x,wt,scale,1d0,0.4d0,ml,md,mu,jac,active,1d-12,1d-13,ok)
      if (ok) error stop 'mixing accepted a divergent feedback'
      diag(2,1,1) = 0d0
      mu(2) = 1d0
      call try_mixing_step(3,2,1,lo,diag,up,rhs,x,wt,scale,1d0,0.4d0,ml,md,mu,jac,active,1d-12,1d-13,ok)
      if (ok) error stop 'mixing accepted an open endpoint'
   end subroutine test_mixing

   subroutine test_reduced()
      real(dp) :: lo(3,3,4), diag(3,3,4), up(3,3,4), rhs(3,4), x(3,4), wt(3,4)
      integer :: i
      logical :: ok
      lo = 0d0
      up = 0d0
      diag = 0d0
      wt = 1d0
      rhs = 0d0
      do i=1,4
         diag(1,1,i) = 2d0
         diag(2,1,i) = -3d0
         rhs(1,i) = 2*i
         rhs(2,i) = -3*i
         if (i>1) then
            lo(3,1,i) = 1
            rhs(3,i) = i-1
         end if
         if (i<4) then
            up(3,1,i) = -1
            rhs(3,i) = rhs(3,i) - i - 1
         end if
      end do
      call try_hydro_step(3,4,1,lo,diag,up,rhs,x,wt,12d0,2d0,1d-8,1d-10,ok)
      if (.not. ok .or. any(x(1,:)/=[1,2,3,4]) .or. any(x(2:,:)/=0d0)) error stop 'reduced direction'
      rhs(3,2) = rhs(3,2)+2d-9
      call try_hydro_step(3,4,1,lo,diag,up,rhs,x,wt,12d0,2d0,1d-8,1d-10,ok)
      if (ok) error stop 'mean residual'
      call try_hydro_step(3,4,1,lo,diag,up,rhs,x,wt,12d0,2d0,1d-9,1d-8,ok)
      if (ok) error stop 'maximum residual'
      call try_hydro_step(3,4,1,lo,diag,up,rhs,x,wt,3d-9,1d-9,2.5d-9,1d-8,ok)
      if (ok) error stop 'forcing term'
   end subroutine test_reduced

   subroutine test_case(n,nz,h,kind)
      integer, intent(in) :: n,nz,h,kind
      real(dp) :: a(n,n,nz),d(n,n,nz),c(n,n,nz),b(n,nz),exact(n,nz),x(n,nz)
      real(dp) :: al(n,n,nz),ad(n,n,nz),ac(n,n,nz),tmp(n)
      integer :: i,j,k,ierr
      type(chemistry_plan) :: plan
      logical :: is_local(nz)

      call random_number(a)
      call random_number(d)
      call random_number(c)
      call random_number(exact)
      a = (a-0.5d0)/n
      d = (d-0.5d0)/n
      c = (c-0.5d0)/n
      exact = exact-0.5d0
      a(:,:,1) = 0
      c(:,:,nz) = 0
      do k=1,nz
         if (kind < 0) then
            if (kind == -1 .or. mod(k,7) < 3) then
               a(h+1:n,:,k) = 0
               c(h+1:n,:,k) = 0
            end if
            d(h+1:n,h+1:n,k) = 0
            do i=h+2,n
               d(i,i-1,k) = -0.25d0
               d(i-1,i,k) = 0.125d0
            end do
         end if
         if (kind == 1 .or. (kind == 2 .and. mod(k,3) == 0)) then
            a(h+1:n,:,k) = 0
            c(h+1:n,:,k) = 0
         end if
         if (kind >= 3) then
            a(h+1:n,:,k) = 0
            c(h+1:n,:,k) = 0
            d(h+1:n,:,k) = 0
            ! Non-contiguous pairs make the packing permutation nontrivial.
            do i=h+1,h+15
               d(i,i+15,k) = 0.05d0
               d(i+15,i,k) = -0.1d0
            end do
            if (kind /= 4) then
               ! A single nonzero anywhere in a component retains it everywhere.
               if (k == 9 .or. k == 21) d(h+18,2,k) = -0.3d0
               if (k == 6) d(h+18,h+2,k) = 0.03d0
            end if
            if (k >= 4 .and. k /= 16 .and. k < nz-1) then
               do j=h+1,n
                  a(j,j,k) = 0.7d0
                  c(j,j,k-1) = -0.6d0
               end do
            end if
         end if
         do i=1,n
            d(i,i,k) = d(i,i,k)+2d0
         end do
         if (kind < 0) then
            tmp = d(n,:,k)
            d(h+2:n,:,k) = d(h+1:n-1,:,k)
            d(h+1,:,k) = tmp
         end if
      end do
      if (kind == 5) then
         ! Custom terms, including a tiny one, disable independent groups.
         a(n,h+1,7) = 1d-120
         c(h+2,1,20) = 0.1d0
      end if
      if (kind >= 3) then
         call find_groups(plan,n,nz,h,a,d,c,is_local)
         if (kind == 3 .and. (plan%retained(7) /= h+4 .or. plan%retained(25) /= h+2)) error stop 'group closure'
         if (kind == 4 .and. plan%retained(17) /= h) error stop 'all independent'
         if (kind == 5 .and. plan%count /= 0) error stop 'custom coupling dropped'
      else if (kind == 1) then
         tmp = d(h+1,:,1)
         d(h+1,:,1) = d(n,:,1)
         d(n,:,1) = tmp
      end if
      do k=1,nz
         b(:,k) = matmul(d(:,:,k),exact(:,k))
         if (k>1) b(:,k) = b(:,k)+matmul(a(:,:,k),exact(:,k-1))
         if (k<nz) b(:,k) = b(:,k)+matmul(c(:,:,k),exact(:,k+1))
      end do
      call block_solve(n,nz,h,a,d,c,b,x,al,ad,ac,ierr)
      if (ierr /= 0 .or. .not. all(abs(x-exact) < 5d-13)) then
         print *, 'failed',n,nz,h,kind,ierr,maxval(abs(x-exact))
         error stop 'wrong solution'
      end if
   end subroutine test_case

   subroutine test_failure()
      real(dp) :: a(3,3,1),d(3,3,1),c(3,3,1),al(3,3,1),ad(3,3,1),ac(3,3,1),b(3,1),x(3,1)
      integer :: ierr
      a = 0
      c = 0
      b = 1
      d = 0
      d(1,2,1) = 1
      d(2,1,1) = 1
      d(3,3,1) = 1
      ! The chemistry block is singular even though the full system is not.
      call block_solve(3,1,1,a,d,c,b,x,al,ad,ac,ierr)
      if (ierr == 0) error stop 'missing local LU failure'
      call block_solve(3,1,0,a,d,c,b,x,al,ad,ac,ierr)
      if (ierr /= 0 .or. any(x /= 1d0)) error stop 'pivoting'
      d = 0
      call block_solve(3,1,0,a,d,c,b,x,al,ad,ac,ierr)
      if (ierr == 0) error stop 'missing singular pivot'
   end subroutine test_failure
end program test_blocks
