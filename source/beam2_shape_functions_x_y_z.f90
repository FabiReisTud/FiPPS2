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
!
!> @details
!> Computes the derivations of the shapefunctions with respect to the global
!> coordinates.
!
!> @author AI, TUD, 2026
!
! =================================================================================================
subroutine beam2_shape_functions_x_y_z(xi,le,node_coordinates,dNidx,dNidy,dNidz,detjac,jac)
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
  double precision, intent(out)                     :: detjac !< Determinant of the jacobian matrix
  double precision, intent(out), dimension(3,3) :: jac !< Jacobi matrix
!
! Internal
!
  double precision, dimension(2) :: Nlinear, dNlineardxi
  double precision, dimension(3) :: e
  double precision               :: e_norm_sq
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
  detjac = 0.d0
!
! =================================================================================================
!
! Calculation
!
  ! Get shape functions and their derivatives w.r.t xi
  call beam2_shape_functions(xi=xi, le=le, Nlinear=Nlinear, dNlineardxi=dNlineardxi)

  ! Compute Jacobian (3x1 for line element)
  e(1) = 0.5d0 * (node_coordinates(2,1) - node_coordinates(1,1))
  e(2) = 0.5d0 * (node_coordinates(2,2) - node_coordinates(1,2))
  e(3) = 0.5d0 * (node_coordinates(2,3) - node_coordinates(1,3))

  jac(1,1) = e(1)
  jac(2,1) = e(2)
  jac(3,1) = e(3)

  ! For a 1D element, we'll use the magnitude of e as a placeholder for detjac if needed, 
  ! but for 1D it is not standard.
  detjac = 0.d0

  ! Compute derivations of the shapefunctions with respect to global coordinates
  ! dN/dx = (dN/dxi) * (e_x / |e|^2)
  e_norm_sq = sum(e**2)

  if (e_norm_sq > 1.d-12) then
      do j = 1, 2
          dNidx(j) = dNlineardxi(j) * e(1) / e_norm_sq
          dNidy(j) = dNlineardxi(j) * e(2) / e_norm_sq
          dNidz(j) = dNlineardxi(j) * e(3) / e_norm_sq
      end do
  end if

! =================================================================================================
!
! Error handling
!
! =================================================================================================

end subroutine beam2_shape_functions_x_y_z
