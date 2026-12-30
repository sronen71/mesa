            ! A diagnostic only. Never pass an unverified trial to evolution.
            block
               use stellar_bdf_test
               use star_utils, only: current_min_xa_hard_limit, current_sum_xa_hard_limit
               use ieee_arithmetic, only: ieee_is_finite
               real(dp) :: gamma
               character(24) :: variant
               real(dp), allocatable :: base(:,:), stage(:,:), x(:,:), al(:), ad(:), au(:)
               real(dp) :: xmin, mass_error, alg, lum
               integer :: j, nh, u
               if (s% use_DGESVX_in_bcyclic .or. s% hydro_matrix_solver /= 'bcyclic') error stop 'requires bcyclic'
               call get_environment_variable('ROS_VARIANT',variant)
               if (variant /= 'standard' .and. variant /= 'stiff' .and. variant /= 'damped') error stop 'unknown formula'
               gamma = 1d0 - sqrt(0.5d0)
               if (variant == 'damped') gamma = 1d0 + sqrt(0.5d0)
               call bd_begin(s)
               bd_on = .true.
               bd_b = 0d0
               bd_a = 1d0/gamma
               nh = s% nvar_hydro
               if (nvar /= nh+s% species .or. s% i_dlnd_dt <= 0) error stop 'expected full stellar system'
               allocate(bd_dx(s% species,nz),bd_dr(nz),bd_dv(nz),bd_de(nz),bd_dke(nz),bd_dpe(nz),source=0d0)
               iter = 1
               s% solver_iter = iter
               s% solver_adjust_iter = 1
               s% solver_dx(:nvar,:nz) = 0d0
               call do_equations(ierr)
               if (ierr /= 0) error stop 'invalid start'
               open(newunit=u,file='trial.txt',status='replace',action='write')
               write(u,*) nz, s% species, s% dt, current_min_xa_hard_limit(s), current_sum_xa_hard_limit(s), tol_max_residual
               base = equ
               ! Keep the matrix as well as its factors intact between stages.
               al = lblk1
               ad = dblk1
               au = ublk1
               b = -base/gamma
               call factor_bcyclic_mtx(ierr)
               if (ierr /= 0) error stop 'invalid factors'
               call solve_bcyclic_mtx(ierr)
               if (ierr /= 0) error stop 'invalid stage one'
               stage = s% x_scale(:nvar,:nz)*soln
               do j = 1, 2
                  if (j == 1) then
                     bd_a = merge(2d0,1d0,variant == 'standard')
                     s% solver_dx(:nvar,:nz) = stage
                  else
                     if (variant == 'standard') then
                        b = -(equ+base)/(2d0*gamma)
                     else
                        ! One frozen correction of the endpoint residual.
                        b = -equ
                     end if
                     lblk1 = al
                     dblk1 = ad
                     ublk1 = au
                     call solve_bcyclic_mtx(ierr)
                     if (ierr /= 0) error stop 'invalid stage two'
                     bd_a = 1d0
                     s% solver_dx(:nvar,:nz) = stage + s% x_scale(:nvar,:nz)*soln
                  end if
                  x = s% xa_start(:s% species,:nz) + s% solver_dx(nh+1:nvar,:nz)
                  if (.not. all(ieee_is_finite(x))) error stop 'nonfinite stage'
                  xmin = minval(x)
                  mass_error = maxval(abs(sum(x,dim=1)-1d0))
                  write(u,*) j, xmin, mass_error, maxval(abs(s% solver_dx(nh+1:nvar,:nz)))
                  if (xmin < current_min_xa_hard_limit(s) .or. mass_error > current_sum_xa_hard_limit(s)) exit
                  call do_equations(ierr)
                  if (ierr /= 0) exit
                  ! Only algebraic rows enter this test. A ROS2 result need
                  ! not solve the original backward Euler energy equation.
                  alg = maxval(abs(equ(s% i_dlnd_dt,:)*s% residual_weight(s% i_dlnd_dt,:nz)))
                  lum = 0d0
                  if (s% i_equL > 0 .and. .not. s% convergence_ignore_equL_residuals) &
                     lum = maxval(abs(equ(s% i_equL,:)*s% residual_weight(s% i_equL,:nz)))
                  write(u,*) alg, lum, maxval(abs(s% xa(:s% species,:nz)-x))
               end do
               close(u)
               if (j > 2) then
                  open(newunit=u,file='endpoint.bin',form='unformatted',access='stream',status='replace')
                  write(u) s% lnT(:nz), s% lnd(:nz), s% xa(:s% species,:nz)
                  close(u)
               end if
               stop
            end block
