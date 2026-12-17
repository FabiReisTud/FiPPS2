!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses. It is inherently
!  coupled to the open-source panel method APAME for providing fluid-structure-
!  interaction capabilites.
!    
!  Copyright (C) 2024 TUD Dresden University of Technology
! 
!  This file is part of FiPPS².
!
!  FiPPS² is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  FiPPS² is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
! =================================================================================================
!
!> @brief
!> Calculates the thermal strain vector at a given point
!
!> @details
!> Calculation of the thermal strain vector at a point given by the natural
!> coordinates xi, eta, zeta; the temperature at this point is interpolated
!> from the nodal temperatures by the shape functions
!
!> @author Florian Dexl, TU Dresden, Diplomarbeit 2015
!
!> $Id: lsolid8_eps_th.f90 484 2024-10-18 14:28:29Z s1080304 $
!> $Author: s1080304 $
!> $Revision: 484 $
!> $Date: 2024-10-18 16:28:29 +0200 (Fr, 18. Okt 2024) $
!
! =================================================================================================
subroutine lsolid8_eps_th(nodal_temps, xi, eta, zeta, ath, eps_th)
! =================================================================================================
!
! use
!
!
! =================================================================================================
!
  implicit none
!
! =================================================================================================
!
! Interface
!   This interface has to be implemented for calling solid20_shapefunctions.
!   This subroutine has optional arguments. It has to be defined for checking implemented data types.    
interface
    subroutine hexa8_shapefunctions_xi_eta_zeta(xi, eta, zeta, Ni, dNidxi, dNideta, dNidzeta)
      double precision, intent(in)                                  :: xi, eta, zeta
      double precision, dimension(8), optional, intent(out)        :: Ni
      double precision, dimension(8), optional, intent(out)        :: dNidxi, dNideta, dNidzeta
    end subroutine hexa8_shapefunctions_xi_eta_zeta
end interface   
!
! =================================================================================================
!
! Include
!
!
! =================================================================================================
!
! Data types
!
! Input
!
double precision, intent(in), dimension(8)   :: nodal_temps !< Temperatures at element nodes
double precision, intent(in)                  :: xi !< xi-coordinate
double precision, intent(in)                  :: eta !< eta-coordinate
double precision, intent(in)                  :: zeta !< zeta-coordinate
double precision, intent(in), dimension(6)    :: ath !< Thermal expansion coefficients
!
! Output
!
double precision, intent(out), dimension(6)   :: eps_th !< Thermal strain vector
!
! Internal
!
integer                          :: err_code=0
integer                          :: ii
double precision                 :: temperature
double precision, dimension(8)  :: Ni
!
! =================================================================================================
!
! Initialisation
!
 temperature = 0.d0
!
! =================================================================================================
!
! Calculation
!
 ! Get values of shape functions
 call hexa8_shapefunctions_xi_eta_zeta(xi,eta,zeta,Ni=Ni)

 ! Interpolate temperature with shape function values
 do ii = 1,8
   temperature = temperature + Ni(ii)*nodal_temps(ii)
 end do

 ! Calculate thermal strain vector in material coordinate system
 eps_th = ath*temperature
!
! =================================================================================================
!
! Error handling
!
9999 continue

if (err_code /= 0) then
   
   write(*,*)                      'An error occured in subroutine'
   write(*,*)                      'lsolid8_eps_th'
   write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
   write(*,*)                      'exit program '
   stop
   
end if

return

end subroutine lsolid8_eps_th
