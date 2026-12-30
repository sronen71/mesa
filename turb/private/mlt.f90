! ***********************************************************************
!
!   Copyright (C) 2010-2021  The MESA Team
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU Lesser General Public License
!   as published by the Free Software Foundation,
!   either version 3 of the License, or (at your option) any later version.
!
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU Lesser General Public License for more details.
!
!   You should have received a copy of the GNU Lesser General Public License
!   along with this program. If not, see <https://www.gnu.org/licenses/>.
!
! ***********************************************************************

module MLT

implicit none

private
public :: calc_MLT

contains

   !> Calculates the outputs of convective mixing length theory.
   !!
   !! @param MLT_option A string specifying which MLT option to use. Currently supported are Cox, Henyey, ML1, ML2, Mihalas. Note that 'TDC' is also a valid input and will return the Cox result. This is for use when falling back from TDC -> MLT, as Cox is the most-similar prescription to TDC.
   !! @param mixing_length_alpha The mixing length parameter.
   !! @param Henyey_MLT_nu_param The nu parameter in Henyey's MLT prescription.
   !! @param Henyey_MLT_y_param The y parameter in Henyey's MLT prescription.
   !! @param chiT dlnP/dlnT|rho
   !! @param chiRho dlnP/dlnRho|T
   !! @param Cp Specific heat at constant pressure (erg/g/K).
   !! @param grav The acceleration due to gravity (cm/s^2).
   !! @param Lambda The mixing length (cm).
   !! @param rho density (g/cm^3).
   !! @param T temperature (K).
   !! @param opacity opacity (cm^2/g)
   !! @param gradr The radiative temperature gradient dlnT/dlnP_{rad}
   !! @param grada The adiabatic temperature gradient dlnT/dlnP|s
   !! @param gradL The Ledoux temperature gradient dlnT/dlnP
   !! @param Gamma The convective efficiency parameter (output).
   !! @param gradT The temperature gradient dlnT/dlnP (output).
   !! @param Y_face The superadiabaticity (dlnT/dlnP - grada, output).
   !! @param conv_vel The convection speed (cm/s).
   !! @param D The chemical diffusion coefficient (cm^2/s).
   !! @param mixing_type Set to convective if convection operates (output).
   !! @param ierr Tracks errors (output).
   subroutine calc_MLT(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, &
                     Henyey_MLT_y_param, chiT, chiRho, Cp, grav, Lambda, rho, &
                     P, T, opacity, gradr, grada, gradL, Gamma, gradT, Y_face, &
                     conv_vel, D, mixing_type, max_conv_vel, ierr)
      use const_def, only: dp, clight, convective_mixing, crad, no_mixing, one_third
      use math_lib, only: pow
      use num_lib
      use utils_lib
      use auto_diff
      type(auto_diff_real_star_order1), intent(in) :: chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, gradr, grada, gradL
      character(len=*), intent(in) :: MLT_option
      real(dp), intent(in) :: mixing_length_alpha, Henyey_MLT_nu_param, Henyey_MLT_y_param, max_conv_vel
      type(auto_diff_real_star_order1), intent(out) :: Gamma, gradT, Y_face, conv_vel, D
      integer, intent(out) :: mixing_type, ierr

      real(dp) :: ff1, ff2, ff3, ff4, g, derivative, change
      integer :: iter
      type(auto_diff_real_star_order1) :: &
         Q, omega, a0, ff4_omega2_plus_1, A_1, A_2, &
         A_numerator, A_denom, A, delta, &
         radiative_conductivity, convective_conductivity
      include 'formats'
      ierr = 0
      mixing_type = no_mixing
      if (gradr > gradL) then
         ! Convection zone

         Q = chiT/chiRho  ! 'Q' param  C&G 14.24
         if (MLT_option == 'Cox' .or. MLT_option == 'TDC') then  ! this assumes optically thick
            a0 = 9d0/4d0
            convective_conductivity = &
               Cp*grav*pow2(Lambda)*rho*(sqrt(Q*rho/(2d0*P)))/9d0  ! erg / (K cm sec)
            radiative_conductivity = &
               (4d0/3d0*crad*clight)*pow3(T)/(opacity*rho)  ! erg / (K cm sec)
            A = convective_conductivity / radiative_conductivity  !  unitless.
         else
            select case(trim(MLT_option))
            case ('Henyey')
               ff1=1.0d0/Henyey_MLT_nu_param
               ff2=0.5d0
               ff3=8.0d0/Henyey_MLT_y_param
               ff4=1.0d0/Henyey_MLT_y_param
            case ('ML1')
               ff1=0.125d0
               ff2=0.5d0
               ff3=24.0d0
               ff4=0.0d0
            case ('ML2')
               ff1=1.0d0
               ff2=2.0d0
               ff3=16.0d0
               ff4=0.0d0
            case ('Mihalas')
               ff1=0.125d0
               ff2=0.5d0
               ff3=16.0d0
               ff4=2.0d0
            case default
               write(*,'(3a)') 'Error: ', trim(MLT_option), ' is not an allowed MLT option'
               call mesa_error(__FILE__,__LINE__)
            end select

            omega = Lambda*rho*opacity
            ff4_omega2_plus_1 = ff4/pow2(omega) + 1d0
            a0 = (3d0/16d0)*ff2*ff3/ff4_omega2_plus_1
            A_1 = 4d0*Cp*sqrt(ff1*P*Q*rho)
            A_2 = mixing_length_alpha*omega*ff4_omega2_plus_1
            A_numerator = A_1*A_2
            A_denom = ff3*crad*clight*pow3(T)
            A = A_numerator/A_denom
         end if

         ! Solve g + g^2 + a0*g^3 = A^2*(gradr - gradL) (C&G 14.82).
         ! Each positive term gives an upper bound on the unique positive
         ! root. Start at the smallest bound, then use monotone Newton on
         ! this convex function. The relative correction avoids g^3, even
         ! when radiative and convective conductivities differ enormously.
         delta = pow2(A)*(gradr - gradL)
         if (delta%val <= 0d0 .or. a0%val <= 0d0 .or. is_bad(delta%val) .or. is_bad(a0%val)) then
            ierr = -1
            return
         end if
         g = min(delta%val, sqrt(delta%val))
         if (a0%val*g > 1d0) g = min(g, pow(delta%val,one_third)/pow(a0%val,one_third))
         do iter = 1, digits(g)
            derivative = 1d0 + g*(2d0 + 3d0*a0%val*g)
            change = (1d0 + g*(1d0 + a0%val*g) - delta%val/g)/derivative
            g = g*(1d0 - change)
            if (abs(change) <= 4*epsilon(g)) exit
         end do
         if (iter > digits(g)) then
            ierr = -1
            return
         end if
         Gamma%val = g
         derivative = 1d0 + g*(2d0 + 3d0*a0%val*g)
         Gamma%d1Array = delta%d1Array/derivative - (g*g/derivative)*g*a0%d1Array

         conv_vel = mixing_length_alpha*sqrt(Q*P/(8d0*rho))*Gamma / A

         ! convective velocity limiter
         if (conv_vel%val > max_conv_vel) conv_vel%val = max_conv_vel

         D = conv_vel*Lambda/3d0     ! diffusion coefficient [cm^2/sec]

         ! From the cubic, 1 - Zeta = (1+g)/(1+g+a0*g^2).
         ! Computing Zeta first loses the small radiative component when
         ! gradr is large. The gradient and its derivatives both suffer.
         Y_face = (gradr-gradL)*((1d0+Gamma)/(1d0+Gamma+a0*pow2(Gamma)))
         gradT = gradL + Y_face
         if (Y_face > 0d0) mixing_type = convective_mixing
      else
         Gamma = -1d99
         conv_vel = 0d0
         D = 0d0
         gradT = gradr
         Y_face = gradT - gradL
      end if

   end subroutine calc_MLT

end module MLT
