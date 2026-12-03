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
!  the Free Software Foundation, either version 2 of the License, or
!  (at your option) any later version.
!
!  FiPPS² is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for details.
!
! =================================================================================================
!
!> @brief
!> Subroutine for computing the shapefunctions of a beam2 element in 3D.
!> WARNING: The xi-Interval is [0,1] instead of [-1,1]...this is to conform with the existing beam2_shape_functions-routine!
!
!> @details
!> Computes the derivations of the shapefunctions with respect to the global
!> coordinates.
!> WARNING: The xi-Interval is [0,1] instead of [-1,1]...this is to conform with the existing beam2_shape_functions-routine!
!
!> @author Reisener, TUD, 2026
!
! =================================================================================================
subroutine beam2_shape_functions_x_y_z(xi,le,node_coordinates,dNidx,dNidy,dNidz,ds,jac)
! =================================================================================================
! use
!
interface
    subroutine beam2_shape_functions(xi,le,Ncubic1,Ncubic2,Nlinear,dNcubic1dxi,dNcubic2dxi,dNlineardxi)
      double precision, intent(in)                          :: xi
      double precision, intent(in)                          :: le
      double precision, dimension(2), optional, intent(out) :: Ncubic1
      double precision, dimension(2), optional, intent(out) :: Ncubic2
      double precision, dimension(2), optional, intent(out) :: Nlinear
      double precision, dimension(2), optional, intent(out) :: dNcubic1dxi
      double precision, dimension(2), optional, intent(out) :: dNcubic2dxi
      double precision, dimension(2), optional, intent(out) :: dNlineardxi
    end subroutine beam2_shape_functions
end interface

!
! Data types
!
! Input
!
  double precision                      :: xi !< Natural coordinate xi
  double precision                      :: le !< Length of beam element
  double precision, dimension(2,3)       :: node_coordinates !< Global coordinates of the nodes
!
! Output
!
  double precision, intent(out), dimension(2) :: dNidx !< Derivations with respect to x
  double precision, intent(out), dimension(2) :: dNidy !< Derivations with respect to y
  double precision, intent(out), dimension(2) :: dNidz !< Derivations with respect to z
  double precision, intent(out)               :: ds !< Determinant of the jacobian matrix
  double precision, intent(out), dimension(3) :: jac !< Jacobi matrix
!
! Internal
!
  double precision, dimension(2) :: Ncubic1,Ncubic2,Nlinear,dNcubic1dxi,dNcubic2dxi,dNlineardxi
  double precision               :: jac_norm_sq
  integer                        :: j
!
! =================================================================================================
!
! Initialisation
!
  dNidx = 0.d0
  dNidy = 0.d0
  dNidz = 0.d0
  jac = 0.d0
  ds = 0.d0
!
! =================================================================================================
!
! Calculation
!
  ! Get shape functions and their derivatives w.r.t xi
  call beam2_shape_functions(xi,le,Ncubic1,Ncubic2,Nlinear,dNcubic1dxi,dNcubic2dxi,dNlineardxi)

  ! Compute Jacobian (3x1 for line element)
  jac(1) = (node_coordinates(2,1) - node_coordinates(1,1))/(1.d0)
  jac(2) = (node_coordinates(2,2) - node_coordinates(1,2))/(1.d0)
  jac(3) = (node_coordinates(2,3) - node_coordinates(1,3))/(1.d0)
  !
  ds = sqrt(sum(jac**2))

  ! Compute derivations of the shapefunctions with respect to global coordinates
  ! dNi/dx = (dN/dxi) * (jac_x / |jac|^2)
  jac_norm_sq = sum(jac**2)

  ! Use linear shape functions, maybe change in the future
  if (jac_norm_sq > 1.d-12) then
      do j = 1, 2
          dNidx(j) = dNlineardxi(j) * jac(1) / jac_norm_sq
          dNidy(j) = dNlineardxi(j) * jac(2) / jac_norm_sq
          dNidz(j) = dNlineardxi(j) * jac(3) / jac_norm_sq
      end do
  end if

! =================================================================================================
!
! Error handling
!
! =================================================================================================

end subroutine beam2_shape_functions_x_y_z
