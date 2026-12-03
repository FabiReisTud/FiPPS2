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
!> element conduction matrix for beam2 element
!
!> @details
!> element conduction matrix for beam2 element
!
!> @author Reisener, TU Dresden, 2026
!
! =================================================================================================
subroutine sol3_tbeam2_cond(fesim,node_coords,node_ids,beam2Num,elemNum,k,c_elem)
! =================================================================================================
! Use
  use integration_schemes
  use fesimulation_typen
!
! =================================================================================================
!
! Include
!
!
! =================================================================================================
!
  implicit none
!
! =================================================================================================
!
! Interfaces
interface
  subroutine beam2_get_properties(fesim,ii,AA,I11,I22,I12,It,Emat,Gmat)
    use fesimulation_typen
    ! Input
    integer, intent(in)                             :: ii    !< Beam2-Element-ID
    ! Output
    double precision, intent(out)                   :: AA    !< beam cross section area
    double precision, intent(out)                   :: I11   !< beam cross section moments of inertia about
    double precision, intent(out)                   :: I22   !< beam cross section moments of inertia about
    double precision, intent(out)                   :: I12   !< beam cross section product of inertia
    double precision, intent(out)                   :: It    !< beam cross section torsional moment of inertia
    double precision, intent(out)                   :: Emat  !< material youngs modulus
    double precision, intent(out)                   :: Gmat  !< material shear modulus
    ! Input + Output
    type(fe_simulation), intent(inout)              :: fesim
  end subroutine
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
  subroutine beam2_shape_functions_x_y_z(xi,le,node_coordinates,dNidx,dNidy,dNidz,ds,jac)
    ! Input
    double precision  :: xi,le,node_coordinates(2,3)
    ! Output
    double precision, intent(out) :: dNidx(2),dNidy(2),dNidz(2),ds,jac(3)
  end subroutine
end interface
! =================================================================================================
!
! Data types
!
! Input
!
  type(fe_simulation), intent(inout)      :: fesim
  double precision, intent(in)         :: node_coords(2,3)  !< nodal coordinates of element nodes
  integer, intent(in)                  :: node_ids(2)       !< node-ids
  integer, intent(in)                  :: beam2Num           !< index of the beam2 element in fesim%elemente%beam2s
  integer, intent(in)                  :: elemNum           !< element number (eid)
  type(thermal_curve_type), intent(in) :: k                  !< thermal curve of element
!
! Output
!
  double precision, intent(out), dimension(2,2) :: c_elem !< 2x2-Element conduction matrix
!
! Internal
!
  integer                              :: err_code=0, ii,jj,kk
  double precision                     :: AA, I11, I22, I12, It, Emat, Gmat ! properties of beam2
  double precision                     :: le, c, T_node(2), T_ip
  double precision                     :: xi(2), w_xi(2), Ncubic1(2),Ncubic2(2),Nlinear(2),dNcubic1dxi(2),dNcubic2dxi(2),dNlineardxi(2) ! Shapefunction and its derivatives
  double precision                     :: ds, jac(3), dNidx(2),dNidy(2),dNidz(2)
!
! =================================================================================================
!
! Initialisation
!
  T_node = 0.d0
  c_elem = 0.d0
!
! =================================================================================================
!
! Calculation
!
  ! get beam2-element material stiffness and section properties
  call beam2_get_properties(fesim,beam2Num,AA,I11,I22,I12,It,Emat,Gmat)

  ! get element length
  le = sqrt(sum((node_coords(1,:)-node_coords(2,:))**2))
  if (le <= 0.d0) then
     write(*,*) 'for beam2 number: ', elemNum
     write(*,*) 'element length is zero or negative'
     err_code = 2
     goto 9999
  end if

  ! Get Nodal temperatures
  if (fesim%thermal%iteration>1) then
      do ii=1,2
          if (node_ids(ii) >= 1 .and. node_ids(ii) <= size(fesim%thermal%temperature)) then
              T_node(ii) = fesim%thermal%temperature(node_ids(ii))
          end if
      end do
  else
      T_node = fesim%thermal%tref
  end if

  ! Get Gauss points and weights for 2-point 1d-integration
  ! call gauss_integration(2, xi, w_xi) ! <--cant use this, because it goes from xi=[-1,1], but legacy beam2_shape_function-routine needs xi=[0,1]
  ! Therefore, compute xi and w_xi manually:
  xi(1) = 0.5 + 1/sqrt(12.0)
  xi(2) = 0.5 - 1/sqrt(12.0)
  w_xi = 0.5d0

  ! Iter over Gauss Points
  do ii=1,2
    ! Get shape function etc. @ IP
    call beam2_shape_functions(xi(ii),le,Ncubic1,Ncubic2,Nlinear)
    ! Get Temperature @ IP (linear shape function)
    T_ip = T_node(1) * Nlinear(1) * w_xi(1) + T_node(2) * Nlinear(2) * w_xi(2)
    ! Get thermal conductivity @ T_ip
    c = thermal_curve_eval(k,T_ip)
    ! Get derivative of shape function @ IP
    call beam2_shape_functions_x_y_z(xi(ii),le,node_coords,dNidx,dNidy,dNidz,ds,jac)
    do jj = 1,2
      do kk =1,2
        c_elem(jj,kk) = c_elem(jj,kk) + c*AA*w_xi(ii)*ds* &
                        (dNidx(jj)*dNidx(kk) + dNidy(jj)*dNidy(kk) + dNidz(jj)*dNidz(kk))
      end do
    end do
  end do

! =================================================================================================
!
! Error handling
!
9999 continue

  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'sol3_tbeam2_cond'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

return

end subroutine sol3_tbeam2_cond
