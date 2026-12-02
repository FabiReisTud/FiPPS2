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
! Data types
!
! Input
!
  type(fe_simulation), intent(in)      :: fesim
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
  integer                              :: err_code=0, ii
  double precision                     :: AA, I11, I22, I12, It, Emat, Gmat
  double precision                     :: le, c, T_mid
  double precision                     :: mid_coords(3)
!
! =================================================================================================
!
! Initialisation
!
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

  ! get midpoint temperature for thermal conductivity evaluation
  mid_coords = 0.5d0 * (node_coords(1,:) + node_coords(2,:))

  T_mid = 0.d0
  if (allocated(fesim%thermal%temperature)) then
      do ii=1,2
          if (node_ids(ii) >= 1 .and. node_ids(ii) <= size(fesim%thermal%temperature)) then
              T_mid = T_mid + 0.5d0 * fesim%thermal%temperature(node_ids(ii))
          end if
      end do
  else
      T_mid = fesim%thermal%tref
  end if

  c = thermal_curve_eval(k,T_mid)

  ! axial conduction matrix: (c*AA/le) * [1, -1; -1, 1]
  if (le > 0.d0) then
      c_elem(1,1) = c*AA/le
      c_elem(1,2) = -c*AA/le
      c_elem(2,1) = -c*AA/le
      c_elem(2,2) = c*AA/le
  else
     write(*,*) 'for beam2 number: ', elemNum
     write(*,*) 'element length is zero or negative'
     err_code = 2
     goto 9999
  end if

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

end subroutine sol3_tbeam2_cond
