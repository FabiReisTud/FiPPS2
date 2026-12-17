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
!> Subroutine for computing the shapefunctions of a quad8 element in 3D.
!
!> @details
!> Computes the derivations of the shapefunctions with respect to the global
!> coordinates.
!
!> @author AI, TUD, 2026
!
! =================================================================================================
subroutine quad8_ansatzfunction_x_y_z(xi,eta,node_coordinates,dNidx,dNidy,dNidz,dA,jac)
! =================================================================================================
! use
!
! =================================================================================================
!
! Interfaces
    interface
    subroutine quad8_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      double precision, intent(in)                                  :: xi
      double precision, intent(in)                                  :: eta
      double precision, dimension(8), optional, intent(out)         :: Ni
      double precision, dimension(8), optional, intent(out)         :: dNidxi
      double precision, dimension(8), optional, intent(out)         :: dNideta
      double precision, dimension(8), optional, intent(out)         :: d2Nidxi2
      double precision, dimension(8), optional, intent(out)         :: d2Nidxideta
      double precision, dimension(8), optional, intent(out)         :: d2Nidetadxi
      double precision, dimension(8), optional, intent(out)         :: d2Nideta2
    end subroutine quad8_ansatzfunction_xieta
end interface
! =================================================================================================
!
! Data types
!
! Input
!
  double precision                      :: xi !< Natural coordinate xi
  double precision                      :: eta !< Natural coordinate eta
  double precision, dimension(8,3)       :: node_coordinates !< Global coordinates of the nodes
!
! Output
!
  double precision, intent(out), dimension(8) :: dNidx !< Derivations with respect to x
  double precision, intent(out), dimension(8) :: dNidy !< Derivations with respect to y
  double precision, intent(out), dimension(8) :: dNidz !< Derivations with respect to z
  double precision, intent(out)                     :: dA !< Determinant of the jacobian matrix
  double precision, intent(out), dimension(3,3) :: jac !< Jacobi matrix
!
! Internal
!
  double precision, dimension(8) :: Ni, dNidxi, dNideta
  double precision, dimension(3,2) :: j_pinv
  double precision, dimension(2,2) :: jt_j
  double precision, dimension(2,2) :: inv_jt_j
  double precision               :: det_j2d
  integer                         :: i, j, k, l, m
!
! =================================================================================================
!
! Initialisation
!
  dNidx = 0.d0
  dNidy = 0.d0
  dNidz = 0.d0
  jac = 0.d0
  dA = 0.d0
!
! =================================================================================================
!
! Calculation
!
  ! 1. Get shape functions and derivatives in natural coordinates
  call quad8_ansatzfunction_xieta(xi=xi, eta=eta, Ni=Ni, dNidxi=dNidxi, dNideta=dNideta)

  ! 2. Compute Jacobian matrix (3x2 for quad8 in 3D)
  do j = 1, 2
      do i = 1, 3
          jac(i,j) = 0.d0
          do k = 1, 8
              if (j == 1) then
                  jac(i,j) = jac(i,j) + dNidxi(k) * node_coordinates(k,i)
              else
                  jac(i,j) = jac(i,j) + dNideta(k) * node_coordinates(k,i)
              end if
          end do
      end do
  end do

  ! 3. Compute derivatives in global coordinates using pseudo-inverse
  ! J_pinv = (J^T J)^-1 J^T

  ! Compute J^T * J (2x2)
  jt_j = 0.d0
  do j = 1, 2
      do l = 1, 2
          do i = 1, 3
              jt_j(j,l) = jt_j(j,l) + jac(i,j) * jac(i,l)
          end do
      end do
  end do

  det_j2d = jt_j(1,1)*jt_j(2,2) - jt_j(1,2)*jt_j(2,1)

  if (det_j2d > 0.d0) then
      ! Compute (J^T J)^-1
      inv_jt_j(1,1) =  jt_j(2,2) / det_j2d
      inv_jt_j(1,2) = -jt_j(1,2) / det_j2d
      inv_jt_j(2,1) = -jt_j(2,1) / det_j2d
      inv_jt_j(2,2) =  jt_j(1,1) / det_j2d

      ! Compute J_pinv (3x2)
      j_pinv = 0.d0
      do i = 1, 3
          do m = 1, 2
              do l = 1, 2
                  j_pinv(i,m) = j_pinv(i,m) + inv_jt_j(m,l) * jac(i,l)
              end do
          end do
      end do

      ! Compute global derivatives
      do k = 1, 8
          dNidx(k) = j_pinv(1,1)*dNidxi(k) + j_pinv(1,2)*dNideta(k)
          dNidy(k) = j_pinv(2,1)*dNidxi(k) + j_pinv(2,2)*dNideta(k)
          dNidz(k) = j_pinv(3,1)*dNidxi(k) + j_pinv(3,2)*dNideta(k)
      end do

      ! Area scaling factor
      dA = sqrt(det_j2d)
  else
    write(*,*) 'Error in quad8_ansatzfunction_x_y_z.f90!'
    write(*,*) 'Non positive jacobi determinant, likely due to malformed element.'
    write(*,*) 'xi=',xi,'  eta=',eta
    write(*,*) 'node coordinates= '
    write(*,*) node_coordinates
    write(*,*) 'Stopping FiPPS2'
    stop
  end if

! =================================================================================================
!
! Error handling
!
! =================================================================================================

end subroutine quad8_ansatzfunction_x_y_z
