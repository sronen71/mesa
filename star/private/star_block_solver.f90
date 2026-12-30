! A one-RHS block tridiagonal solver for the scaled stellar Newton equations.
! Use the actual off-diagonal blocks to decide where chemistry can be eliminated
! locally. No tolerance on a reaction rate or on mixing is used.
!
! 1. Eliminate independent groups across entire mixed intervals. Eliminate
!    all chemical variables locally where neither interface mixes them.
! 2. Such a local zone now has only nh variables. Use it as an anchor.
!    Sweep the intervening rows toward each interval's midpoint from both
!    ends in parallel. A sweep keeps its link to the starting anchor.
! 3. Eliminate the midpoints, solve the small block tridiagonal system of
!    anchors, and recover every variable in reverse order. Check the
!    residual in the unmodified system before returning to Newton.
module star_block_solver

   use star_chem_groups, only: chemistry_plan, find_groups, solve_groups, restore_groups
   use const_def, only: dp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

   implicit none
   private
   public :: block_solve, try_hydro_step, try_mixing_step

contains

   ! An inexact Newton direction with dx_chem = 0. The small solve checks
   ! its own backward error. We independently check ALL omitted equations,
   ! using the same weights as sizequ. A failed test requests a full solve.
   subroutine try_hydro_step(n, nz, h, lower, diag, upper, rhs, x, weight, &
            old_max, old_avg, tol_max, tol_avg, accepted)
      integer, intent(in) :: n, nz, h
      real(dp), intent(in) :: lower(n,n,nz), diag(n,n,nz), upper(n,n,nz), rhs(n,nz), weight(n,nz)
      real(dp), intent(in) :: old_max, old_avg, tol_max, tol_avg
      real(dp), intent(out) :: x(n,nz)
      logical, intent(out) :: accepted
      real(dp), allocatable :: a(:,:,:), b(:,:,:), c(:,:,:), l(:,:,:), d(:,:,:), u(:,:,:), y(:,:), z(:,:)
      real(dp) :: r(n), worst, avg
      logical :: bad
      integer :: j, k, stat

      accepted = .false.
      if (h < 1 .or. h >= n .or. nz < 1) return
      if (min(tol_max, tol_avg) <= 0d0) return
      if (old_max <= tol_max .and. old_avg <= tol_avg) return
      allocate(a(h,h,nz), b(h,h,nz), c(h,h,nz), l(h,h,nz), d(h,h,nz), u(h,h,nz), y(h,nz), z(h,nz))
      !$omp parallel do
      do k = 1, nz
         a(:,:,k) = lower(:h,:h,k)
         b(:,:,k) = diag(:h,:h,k)
         c(:,:,k) = upper(:h,:h,k)
         y(:,k) = rhs(:h,k)
      end do
      !$omp end parallel do
      call block_solve(h, nz, h, a, b, c, y, z, l, d, u, stat)
      if (stat /= 0) return

      avg = 0d0
      worst = 0d0
      bad = .false.
      !$omp parallel do private(j,r) reduction(max:worst) reduction(+:avg) reduction(.or.:bad)
      do k = 1, nz
         r = -rhs(:,k)
         do j = 1, h
            r = r + diag(:,j,k)*z(j,k)
            if (k > 1) r = r + lower(:,j,k)*z(j,k-1)
            if (k < nz) r = r + upper(:,j,k)*z(j,k+1)
         end do
         r = abs(r*weight(:,k))
         if (any(.not. ieee_is_finite(r))) bad = .true.
         worst = max(worst, maxval(r(h+1:)))
         avg = avg + sum(r(h+1:))
      end do
      !$omp end parallel do
      if (bad) return
      avg = avg/(real(n,dp)*nz)
      ! The forcing term is at most 1/2, and the target is never looser
      ! than the current component and mean stopping tests.
      if (worst > tol_max .or. avg > tol_avg) return
      if (worst >= 0.5d0*old_max .or. avg >= 0.5d0*old_avg) return
      x(:h,:) = z
      x(h+1:,:) = 0d0
      accepted = .true.
   end subroutine try_hydro_step

   ! First Newton direction after split burning. The chemical equations
   ! couple adjacent zones by diffusion and species locally by reactions.
   ! Precondition with diffusion plus the diagonal destruction rates, then
   ! check the full reaction Jacobian and all structure couplings. A failed
   ! check leaves both the original blocks and the RHS available for fallback.
   subroutine try_mixing_step(n, nz, h, lower, diag, upper, rhs, x, weight, xscale, &
         dt, min_scale, mix_lo, mix_diag, mix_hi, jac, active, tol_max, tol_avg, accepted)
      integer, intent(in) :: n, nz, h
      real(dp), intent(in) :: lower(n,n,nz), diag(n,n,nz), upper(n,n,nz), rhs(n,nz)
      real(dp), intent(in) :: weight(n,nz), xscale(n,nz), dt, min_scale, tol_max, tol_avg
      real(dp), intent(in) :: mix_lo(nz), mix_diag(nz), mix_hi(nz), jac(:,:,:)
      logical, intent(in) :: active(nz)
      real(dp), intent(out) :: x(n,nz)
      logical, intent(out) :: accepted
      integer :: j, k, w, pass, stat
      real(dp) :: worst, avg, score, previous
      logical :: bad
      real(dp), allocatable :: a(:,:,:), b(:,:,:), c(:,:,:), l(:,:,:), d(:,:,:), u(:,:,:)
      real(dp), allocatable :: y(:,:), z(:,:), residual(:,:), scale(:,:), dx(:,:), abundance(:,:)
      real(dp), allocatable :: fraction(:,:), inv(:,:), left(:), right(:)

      accepted = .false.
      if (h < 1 .or. h >= n .or. nz < 1) return
      w = n - h
      if (min(dt,tol_max,tol_avg) <= 0d0 .or. any(shape(jac) < [w,w,nz])) return
      if (any(xscale(h+1:,:) <= 0d0)) return
      if (mix_lo(1) /= 0d0 .or. mix_hi(nz) /= 0d0) return
      if (any(mix_lo < 0d0) .or. any(mix_hi < 0d0) .or. any(mix_diag > 0d0)) return

      allocate(a(h,h,nz), b(h,h,nz), c(h,h,nz), l(h,h,nz), d(h,h,nz), u(h,h,nz), y(h,nz), z(h,nz))
      allocate(residual(w,nz), scale(w,nz), dx(w,nz), abundance(w,nz), fraction(w,nz), inv(w,nz))
      left = dt*mix_lo
      right = dt*mix_hi
      !$omp parallel do private(j)
      do k = 1, nz
         a(:,:,k) = lower(:h,:h,k)
         b(:,:,k) = diag(:h,:h,k)
         c(:,:,k) = upper(:h,:h,k)
         scale(:,k) = max(dt*min_scale,xscale(h+1:,k))
         residual(:,k) = rhs(h+1:,k)
         abundance(:,k) = 0d0
         fraction(:,k) = 1d0
         if (active(k)) then
            do j = 1, w
               fraction(j,k) = 1d0 - dt*min(0d0,jac(j,j,k))
            end do
         end if
      end do
      !$omp end parallel do

      ! Factor each tridiagonal system in physical mass fractions. Store
      ! one minus the normalized upper coefficient as a positive fraction.
      ! This avoids subtracting two large diffusion terms in the next pivot.
      do k = 1, nz
         if (k > 1) fraction(:,k) = fraction(:,k) + left(k)*fraction(:,k-1)
         inv(:,k) = 1d0/(fraction(:,k) + right(k))
         fraction(:,k) = fraction(:,k)*inv(:,k)
      end do
      previous = huge(1d0)
      ! At most two defect corrections. Stop earlier if progress stalls.
      do pass = 1, 3
         do k = 1, nz
            dx(:,k) = -residual(:,k)*scale(:,k)
            if (k > 1) dx(:,k) = dx(:,k) + left(k)*dx(:,k-1)
            dx(:,k) = dx(:,k)*inv(:,k)
         end do
         do k = nz-1, 1, -1
            dx(:,k) = dx(:,k) + right(k)*inv(:,k)*dx(:,k+1)
         end do
         !$omp parallel do
         do k = 1, nz
            abundance(:,k) = abundance(:,k) + dx(:,k)
            x(h+1:,k) = abundance(:,k)/xscale(h+1:,k)
         end do
         !$omp end parallel do
         !$omp parallel do
         do k = 1, nz
            y(:,k) = rhs(:h,k) - matmul(diag(:h,h+1:,k),x(h+1:,k))
            if (k > 1) y(:,k) = y(:,k) - matmul(lower(:h,h+1:,k),x(h+1:,k-1))
            if (k < nz) y(:,k) = y(:,k) - matmul(upper(:h,h+1:,k),x(h+1:,k+1))
         end do
         !$omp end parallel do
         call block_solve(h,nz,h,a,b,c,y,z,l,d,u,stat)
         if (stat /= 0) return

         worst = 0d0
         avg = 0d0
         bad = .false.
         !$omp parallel do reduction(max:worst) reduction(+:avg) reduction(.or.:bad)
         do k = 1, nz
            x(:h,k) = z(:,k)
            dx(:,k) = (dt*mix_diag(k)-1d0)*abundance(:,k)
            if (k > 1) dx(:,k) = dx(:,k) + left(k)*abundance(:,k-1)
            if (k < nz) dx(:,k) = dx(:,k) + right(k)*abundance(:,k+1)
            if (active(k)) dx(:,k) = dx(:,k) + dt*matmul(jac(:w,:w,k),abundance(:,k))
            residual(:,k) = rhs(h+1:,k) - dx(:,k)/scale(:,k) - matmul(diag(h+1:,:h,k),z(:,k))
            if (k > 1) residual(:,k) = residual(:,k) - matmul(lower(h+1:,:h,k),z(:,k-1))
            if (k < nz) residual(:,k) = residual(:,k) - matmul(upper(h+1:,:h,k),z(:,k+1))
            dx(:,k) = abs(residual(:,k)*weight(h+1:,k))
            if (any(.not. ieee_is_finite(dx(:,k)))) bad = .true.
            worst = max(worst,maxval(dx(:,k)))
            avg = avg + sum(dx(:,k))
         end do
         !$omp end parallel do
         if (bad) return
         avg = avg/(real(n,dp)*nz)
         score = max(worst/tol_max,avg/tol_avg)
         if (score <= 1d0) then
            accepted = .true.
            return
         end if
         if (score >= previous) return
         previous = score
      end do
   end subroutine try_mixing_step

   subroutine block_solve(n, nz, nh, lower, diag, upper, rhs, x, l, d, u, ierr)
      integer, intent(in) :: n, nz, nh
      real(dp), target, intent(in) :: lower(n,n,nz), upper(n,n,nz)
      real(dp), intent(in) :: diag(n,n,nz), rhs(n,nz)
      real(dp), intent(out) :: x(n,nz)
      real(dp), intent(inout) :: l(n,n,nz), d(n,n,nz), u(n,n,nz)
      integer, intent(out) :: ierr
      type(chemistry_plan) :: plan
      logical :: is_local(nz)
      integer :: width(nz), i, num, anchor(0:nz+1), order(nz), runs
      real(dp), allocatable :: defect(:,:), prev(:,:)
      real(dp), allocatable :: delta_d(:,:,:,:), delta_x(:,:,:)

      allocate(defect(n,nz), delta_d(nh,nh,nz,2), delta_x(nh,nz,2))
      call find_groups(plan,n,nz,nh,lower,diag,upper,is_local)
      width = plan%retained
      where (is_local) width = nh
      num = count(is_local)
      anchor(0) = 0
      anchor(1:num) = pack([(i,i = 1,nz)],is_local)
      anchor(num+1) = nz+1
      call order_intervals()

      x = rhs
      call solve_once(ierr)
      if (ierr /= 0) return
      if (check_solution()) return
      ! One iterative refinement before asking the caller to use BCYCLIC.
      if (.not. all(ieee_is_finite(defect))) then
         ierr = -1
         return
      end if
      allocate(prev(n,nz))
      prev = x
      x = defect
      call solve_once(ierr)
      if (ierr /= 0) return
      x = x+prev
      if (.not. check_solution()) ierr = -1

   contains

      subroutine order_intervals()
         ! Schedule expensive intervals first. Width is constant within
         ! a mixed region but can change at a non-mixing interface.
         integer :: j, k
         real(dp) :: cost(0:num)
         runs = 0
         do k = 0,num
            if (anchor(k+1) == anchor(k)+1) cycle
            cost(k) = sum(real(width(anchor(k)+1:anchor(k+1)-1),dp)**3)
            j = runs
            do while (j > 0)
               if (cost(order(j)) >= cost(k)) exit
               order(j+1) = order(j)
               j = j-1
            end do
            order(j+1) = k
            runs = runs+1
         end do
      end subroutine order_intervals

      subroutine solve_once(stat)
         integer, intent(out) :: stat
         integer :: k, e, j, s, t, r, q
         real(dp), allocatable :: local_d(:,:)
         call solve_groups(plan,n,nz,nh,lower,diag,upper,x,stat)
         if (stat /= 0) return
         ! The local inverse is only needed for nh+1 solves. Reuse one
         ! scratch block per worker instead of writing every factorization
         ! into the star-sized array and streaming it back from memory.
         !$omp parallel private(e,local_d) reduction(max:stat)
         allocate(local_d(n-nh,n-nh))
         !$omp do schedule(dynamic,4)
         do k = 1,nz
            call condense(k,local_d,e)
            stat = max(stat,abs(e))
         end do
         !$omp end do
         deallocate(local_d)
         !$omp end parallel
         if (stat /= 0) return
         !$omp parallel do schedule(dynamic,4)
         do k = 1,nz
            if (k > 1) call edge(k,k-1,lower(:,:,k),l(:,:,k))
            if (k < nz) call edge(k,k+1,upper(:,:,k),u(:,:,k))
         end do
         !$omp end parallel do

         ! A shared anchor can receive contributions from either side.
         ! Accumulate these independently and combine in a fixed order.
         delta_d = 0d0
         delta_x = 0d0
         !$omp parallel do schedule(static,1) private(s,t,q,e,r) reduction(max:stat)
         do j = 0,2*runs-1
            r = order(1+j/2)
            s = anchor(r)
            t = anchor(r+1)
            q = (s+t)/2
            if (mod(j,2) == 0) then
               call eliminate(s,q,1,l,u,e)
            else
               call eliminate(t,q,-1,u,l,e)
            end if
            stat = max(stat,abs(e))
         end do
         !$omp end parallel do
         if (stat /= 0) return

         !$omp parallel do schedule(static,1) private(s,t,q,e,r) reduction(max:stat)
         do j = 0,runs-1
            r = order(1+j)
            s = anchor(r)
            t = anchor(r+1)
            q = (s+t)/2
            if (width(q) == n) d(:,:,q) = diag(:,:,q)
            if (q > s+1) call forward(q,s,1,l,u)
            if (q < t-1) call forward(q,t,-1,u,l)
            call normalize(q,s,t,l,u,e)
            if (e /= 0) then
               stat = max(stat,abs(e))
               cycle
            end if
            if (s > 0) call advance_anchor(s,q,t,1,l,u)
            if (t <= nz) call advance_anchor(t,q,s,2,u,l)
         end do
         !$omp end parallel do
         if (stat /= 0) return

         call solve_anchors(stat)
         if (stat /= 0) return

         ! Back substitution at the midpoints and along both sweeps.
         !$omp parallel do schedule(static,1) private(s,t,q,r)
         do j = 0,runs-1
            r = order(1+j)
            s = anchor(r)
            t = anchor(r+1)
            q = (s+t)/2
            if (s > 0) call dgemv('N',width(q),nh,-1d0,l(1,1,q),n,x(1,s),1,1d0,x(1,q),1)
            if (t <= nz) call dgemv('N',width(q),nh,-1d0,u(1,1,q),n,x(1,t),1,1d0,x(1,q),1)
         end do
         !$omp end parallel do
         !$omp parallel do schedule(static,1) private(s,t,q,r)
         do j = 0,2*runs-1
            r = order(1+j/2)
            s = anchor(r)
            t = anchor(r+1)
            q = (s+t)/2
            if (mod(j,2) == 0) then
               call recover(s,q,1,l,u)
            else
               call recover(t,q,-1,u,l)
            end if
         end do
         !$omp end parallel do
         !$omp parallel do private(k)
         do j = 1,num
            k = anchor(j)
            call dgemv('N',n-nh,nh,1d0,d(nh+1,1,k),n,x(1,k),1,1d0,x(nh+1,k),1)
         end do
         !$omp end parallel do
         call restore_groups(plan,n,nz,x)
      end subroutine solve_once

      subroutine recover(s,q,step,back,ahead)
         integer, intent(in) :: s,q,step
         real(dp), intent(in) :: back(n,n,nz),ahead(n,n,nz)
         integer :: k
         do k = q-step,s+step,-step
            if (s > 0 .and. s <= nz) &
               call dgemv('N',width(k),nh,-1d0,back(1,1,k),n,x(1,s),1,1d0,x(1,k),1)
            call dgemv('N',width(k),width(k+step),-1d0,ahead(1,1,k),n,x(1,k+step),1,1d0,x(1,k),1)
         end do
      end subroutine recover

      subroutine solve_anchors(stat)
         integer, intent(out) :: stat
         integer :: j,k,s,piv(nh)
         stat = 0
         do j = 1,num
            k = anchor(j)
            s = anchor(j-1)
            d(:nh,:nh,k) = d(:nh,:nh,k)+delta_d(:,:,k,1)+delta_d(:,:,k,2)
            x(:nh,k) = x(:nh,k)+delta_x(:,k,1)+delta_x(:,k,2)
            if (s > 0) then
               call dgemv('N',nh,nh,-1d0,l(1,1,k),n,x(1,s),1,1d0,x(1,k),1)
               call dgemm('N','N',nh,nh,nh,-1d0,l(1,1,k),n,u(1,1,s),n,1d0,d(1,1,k),n)
            end if
            call dgetrf(nh,nh,d(1,1,k),n,piv,stat)
            if (stat /= 0) return
            if (j < num) then
               call dgetrs('N',nh,nh,d(1,1,k),n,piv,u(1,1,k),n,stat)
               if (stat /= 0) return
            end if
            call dgetrs('N',nh,1,d(1,1,k),n,piv,x(1,k),n,stat)
            if (stat /= 0) return
         end do
         do j = num-1,1,-1
            k = anchor(j)
            call dgemv('N',nh,nh,-1d0,u(1,1,k),n,x(1,anchor(j+1)),1,1d0,x(1,k),1)
         end do
      end subroutine solve_anchors

      ! Backward error in the original scaled Newton rows. The absolute
      ! term covers trace-abundance equations with very small right sides.
      logical function check_solution()
         integer :: k, bad
         bad = 0
         !$omp parallel do reduction(max:bad)
         do k = 1, nz
            if (.not. accurate(k)) bad = 1
         end do
         !$omp end parallel do
         check_solution = bad == 0
      end function check_solution

      logical function accurate(k)
         integer, intent(in) :: k
         integer :: i,j,lrows,urows
         real(dp) :: r(n), scale(n), term, tol, v
         tol = 128*n*epsilon(1d0)
         r = -rhs(:,k)
         scale = abs(rhs(:,k))
         ! For isolated zones find_groups has already verified that every
         ! off-zone entry below the hydro rows is exactly zero.
         lrows = merge(nh,n,is_local(k))
         urows = lrows
         if (k == 1) lrows = 0
         if (k == nz) urows = 0
         do j = 1,n
            v = x(j,k)
            !$omp simd private(term)
            do i=1,n
               term = diag(i,j,k)*v
               r(i) = r(i)+term
               scale(i) = scale(i)+abs(term)
            end do
            if (lrows > 0) then
               v = x(j,k-1)
               !$omp simd private(term)
               do i=1,lrows
                  term = lower(i,j,k)*v
                  r(i) = r(i)+term
                  scale(i) = scale(i)+abs(term)
               end do
            end if
            if (urows > 0) then
               v = x(j,k+1)
               !$omp simd private(term)
               do i=1,urows
                  term = upper(i,j,k)*v
                  r(i) = r(i)+term
                  scale(i) = scale(i)+abs(term)
               end do
            end if
         end do
         defect(:,k) = -r
         accurate = all(ieee_is_finite(scale)) .and. all(ieee_is_finite(r)) .and. all(abs(r) <= tol*(1d0+scale))
      end function accurate

      subroutine condense(k, local_d, stat)
         real(dp), intent(inout) :: local_d(n-nh,n-nh)
         integer, intent(in) :: k
         integer, intent(out) :: stat
         integer :: nc
         real(dp) :: b(n-nh,nh+1)

         stat = 0
         nc = n-nh
         if (.not. is_local(k)) then
            if (width(k) /= n) then
               associate (idx => plan%keep(1:width(k),k))
                  d(1:width(k),1:width(k),k) = diag(idx,idx,k)
               end associate
            end if
            return
         end if

         ! x_c = T x_h + z. Store T below the reduced diagonal and z in the tail of x.
         local_d = diag(nh+1:n,nh+1:n,k)
         b(:,1:nh) = -diag(nh+1:n,1:nh,k)
         b(:,nh+1) = x(nh+1:n,k)
         call local_solve(nc,local_d,b,stat)
         if (stat /= 0) return
         d(nh+1:n,1:nh,k) = b(:,1:nh)
         x(nh+1:n,k) = b(:,nh+1)
         d(1:nh,1:nh,k) = diag(1:nh,1:nh,k)
         call dgemm('N','N',nh,nh,nc,1d0,diag(1,nh+1,k),n,d(nh+1,1,k),n,1d0,d(1,1,k),n)
         call dgemv('N',nh,nc,-1d0,diag(1,nh+1,k),n,x(nh+1,k),1,1d0,x(1,k),1)
      end subroutine condense

      ! A local abundance block needs only nh+1 right hand sides.
      ! Work from the last species toward the first. In standard networks
      ! the highly connected light species then enter late, limiting fill.
      ! Use partial row pivoting. Only exact zero updates are skipped.
      subroutine local_solve(m,a,b,stat)
         integer, intent(in) :: m
         real(dp), intent(inout) :: a(m,m),b(m,nh+1)
         integer, intent(out) :: stat
         integer :: j,i,p,r
         real(dp) :: pivot, val, tmp(m), mult(m)

         stat = 0
         do j=m,1,-1
            pivot = abs(a(j,j))
            if (any(abs(a(1:j-1,j)) > pivot)) then
               p = maxloc(abs(a(1:j-1,j)),dim=1)
               tmp(1:j) = a(p,1:j)
               a(p,1:j) = a(j,1:j)
               a(j,1:j) = tmp(1:j)
               do i=1,nh+1
                  val = b(j,i)
                  b(j,i) = b(p,i)
                  b(p,i) = val
               end do
            end if
            if (a(j,j) == 0d0) then
               stat = j
               return
            end if
            if (all(a(1:j-1,j) == 0d0)) cycle
            mult(1:j-1) = a(1:j-1,j)/a(j,j)
            do i=1,j-1
               if (a(j,i) == 0d0) cycle
               val = a(j,i)
               !$omp simd
               do r=1,j-1
                  a(r,i) = a(r,i)-mult(r)*val
               end do
            end do
            do i=1,nh+1
               if (b(j,i) == 0d0) cycle
               val = b(j,i)
               !$omp simd
               do r=1,j-1
                  b(r,i) = b(r,i)-mult(r)*val
               end do
            end do
         end do
         call dtrsm('L','L','N','N',m,nh+1,1d0,a,m,b,m)
      end subroutine local_solve

      subroutine edge(k, j, a, w)
         integer, intent(in) :: k, j
         real(dp), intent(in) :: a(n,n)
         real(dp), intent(out) :: w(n,n)
         integer :: m
         m = width(k)
         ! In a full-width run read the incoming link from the original
         ! system. Materialize the outgoing link only when normalizing it.
         if (m == n .and. width(j) == n) return
         if (plan%retained(k) < n .or. plan%retained(j) < n) then
            w(1:m,1:width(j)) = a(plan%keep(1:m,k),plan%keep(1:width(j),j))
         else
            w(1:m,1:width(j)) = a(1:m,1:width(j))
         end if
         if (.not. is_local(j)) return
         m = nh
         call dgemm('N','N',m,nh,n-nh,1d0,a(1,nh+1),n,d(nh+1,1,j),n,1d0,w,n)
         call dgemv('N',m,n-nh,-1d0,a(1,nh+1),n,x(nh+1,j),1,1d0,x(1,k),1)
      end subroutine edge

      ! Swap back/ahead for a right-to-left sweep. The outer endpoint s
      ! may be a sentinel, in which case there is no anchor to update.
      subroutine eliminate(s,q,step,back,ahead,e)
         integer, intent(in) :: s,q,step
         integer, intent(out) :: e
         integer :: k
         real(dp), intent(inout) :: back(n,n,nz),ahead(n,n,nz)
         e = 0
         do k = s+step,q-step,step
            if (width(k) == n) d(:,:,k) = diag(:,:,k)
            if (k /= s+step) call forward(k,s,step,back,ahead)
            call normalize(k,s,k+step,back,ahead,e)
            if (e /= 0) return
            if (s > 0 .and. s <= nz) call advance_anchor(s,k,k+step,merge(1,2,step > 0),back,ahead)
         end do
      end subroutine eliminate

      subroutine normalize(k,s,t,back,ahead,stat)
         integer, intent(in) :: k,s,t
         real(dp), intent(inout) :: back(n,n,nz),ahead(n,n,nz)
         integer, intent(out) :: stat
         integer :: m, piv(n)
         m = width(k)
         call dgetrf(m,m,d(1,1,k),n,piv,stat)
         if (stat /= 0) return
         if (s > 0 .and. s <= nz) then
            call dgetrs('N',m,nh,d(1,1,k),n,piv,back(1,1,k),n,stat)
            if (stat /= 0) return
         end if
         if (t > 0 .and. t <= nz) then
            if (m == n .and. width(t) == n) then
               if (t > k) then
                  ahead(:,:,k) = upper(:,:,k)
               else
                  ahead(:,:,k) = lower(:,:,k)
               end if
            end if
            call dgetrs('N',m,width(t),d(1,1,k),n,piv,ahead(1,1,k),n,stat)
            if (stat /= 0) return
         end if
         call dgetrs('N',m,1,d(1,1,k),n,piv,x(1,k),n,stat)
      end subroutine normalize

      ! Eliminate k-step from row k. Standard diffusive mixing has only
      ! one entry per abundance row. Check for this pattern explicitly
      ! and use the dense product for all other stencils.
      subroutine forward(k,s,step,back,ahead)
         integer, intent(in) :: k,s,step
         real(dp), target, intent(inout) :: back(n,n,nz)
         real(dp), intent(inout) :: ahead(n,n,nz)
         integer :: m,p,j
         real(dp) :: tmp(n,nh),coeff(n)
         logical :: simple
         real(dp), pointer, contiguous :: link(:,:)
         m = width(k)
         p = width(k-step)
         if (m == n .and. p == n) then
            if (step > 0) then
               link => lower(:,:,k)
            else
               link => upper(:,:,k)
            end if
         else
            link => back(:,:,k)
         end if
         call dgemv('N',m,p,-1d0,link(1,1),n,x(1,k-step),1,1d0,x(1,k),1)
         simple = m == p .and. m > nh .and. nh > 0
         if (simple) then
            do j = 1,m
               if (any(link(nh+1:j-1,j) /= 0d0) .or. any(link(max(nh,j)+1:m,j) /= 0d0)) then
                  simple = .false.
                  exit
               end if
            end do
         end if
         if (simple) then
            call dgemm('N','N',nh,m,p,-1d0,link(1,1),n,ahead(1,1,k-step),n,1d0,d(1,1,k),n)
            do j = nh+1,m
               coeff(j) = link(j,j)
            end do
            do j = 1,m
               d(nh+1:m,j,k) = d(nh+1:m,j,k)-coeff(nh+1:m)*ahead(nh+1:m,j,k-step)
            end do
         else
            call dgemm('N','N',m,m,p,-1d0,link(1,1),n,ahead(1,1,k-step),n,1d0,d(1,1,k),n)
         end if
         if (s == 0 .or. s > nz) return
         call dgemm('N','N',m,nh,p,-1d0,link(1,1),n,back(1,1,k-step),n,0d0,tmp,n)
         back(1:m,1:nh,k) = tmp(1:m,1:nh)
      end subroutine forward

      ! Eliminate row k from its starting anchor s, extending the
      ! connection to the next remaining row on this side.
      subroutine advance_anchor(s,k,next,side,back,ahead)
         integer, intent(in) :: s,k,next,side
         real(dp), intent(inout) :: back(n,n,nz),ahead(n,n,nz)
         integer :: m,p
         real(dp) :: tmp(nh,n)
         m = width(k)
         call dgemv('N',nh,m,-1d0,ahead(1,1,s),n,x(1,k),1,1d0,delta_x(1,s,side),1)
         call dgemm('N','N',nh,nh,m,-1d0,ahead(1,1,s),n,back(1,1,k),n,1d0,delta_d(1,1,s,side),nh)
         if (next <= 0 .or. next > nz) return
         p = width(next)
         call dgemm('N','N',nh,p,m,-1d0,ahead(1,1,s),n,ahead(1,1,k),n,0d0,tmp,nh)
         ahead(1:nh,1:p,s) = tmp(:,1:p)
      end subroutine advance_anchor
   end subroutine block_solve
end module star_block_solver
