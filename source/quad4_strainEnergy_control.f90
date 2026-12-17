!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
! =================================================================================================
!
!> @brief
!> Control subroutine for computing elemental strain energies for quad4 elements
!
! =================================================================================================
subroutine quad4_strainEnergy_control (fesim, dispg, nodal_temperatures, quad4temperatures, tse)
! =================================================================================================
! Use 
  use konstanten
  use fesimulation_typen

#include "petsc/finclude/petscmat.h"
  use petscmat
! =================================================================================================
! Datatypes 
  implicit none

  type(fe_simulation)                                             :: fesim
  double precision, dimension(:), intent(in)                      :: dispg(fesim%num_dof)
  double precision, dimension(fesim%num_nodes), intent(in)        :: nodal_temperatures
  double precision, dimension(size(fesim%elemente%quad4s,1)), intent(in) :: quad4temperatures
  double precision, dimension(fesim%num_elements), intent(out)    :: tse

  double precision, dimension(24)                 :: disp_quad4
  double precision                                :: quad4_tse
  double precision, dimension(:,:), allocatable   :: athTemp
  double precision, dimension(4)                  :: ntemps
  integer                                         :: pos, kk, ll, jj
  integer                                         :: err_code=0
  double precision, dimension(4,3)                :: node_coords
  double precision                                :: E, nue, fac
  double precision, dimension(6,6,1)              :: CTemp, TTemp
  double precision, dimension(1)                  :: lthTemp
  integer, dimension(1)                           :: nopTemp
! =================================================================================================
! Init 
  tse = 0.d0
! =================================================================================================
! Calc
  do jj=1,size(fesim%elemente%quad4s,1)
    do kk=1,4
      pos = (fesim%elemente%quad4s(jj)%nids(kk)-1)*ndof+1
      do ll=1,ndof
        disp_quad4(ll+(kk-1)*ndof) = dispg(pos+ll-1)
      end do
    end do

    do kk = 1,4
      node_coords(kk,1:3) = fesim%knoten%nodes(fesim%elemente%quad4s(jj)%nids(kk))%coords(1:3)
    end do

    ntemps = 0.d0
    if (fesim%is_quad4temp == .true.) then
      ntemps(:) = quad4temperatures(jj)
    else if (fesim%is_temperature == .true.) then
      do kk = 1,4
        ntemps(kk) = nodal_temperatures(fesim%elemente%quad4s(jj)%nids(kk))
      end do
    end if

    quad4_tse = 0.d0

    if (fesim%elemente%quad4s(jj)%propType == 1) then
      E   = fesim%materialien%mat1s(fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%intMat1ID)%ym
      nue = fesim%materialien%mat1s(fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%intMat1ID)%nu
      fac = E / (1.d0 - nue**2)

      CTemp = 0.d0
      CTemp(1,1,1) = fac;          CTemp(1,2,1) = nue*fac;
      CTemp(2,1,1) = CTemp(1,2,1); CTemp(2,2,1) =     fac;
      CTemp(3,3,1) = 0.d0
      CTemp(4,4,1) = fac * (1.d0 - nue)/2.d0
      CTemp(5,5,1) = fac * (1.d0 - nue)/2.d0
      CTemp(6,6,1) = CTemp(5,5,1)

      TTemp = 0.d0
      do kk = 1, 6
        TTemp(kk,kk,1) = 1.d0
      end do

      lthTemp = fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%mt
      nopTemp = 2

      allocate(athTemp(6,1))
      athTemp(1:3,1) = fesim%materialien%mat1s(fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%intMat1ID)%ath
      athTemp(4:6,1) = 0.d0

      call quad4_strainEnergy(1, &
                     & CTemp, &
                     & TTemp, &
                     & lthTemp, &
                     & fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%mt, &
                     & node_coords, &
                     & nip_quad8, &
                     & nopTemp, &
                     & 93, &
                     & fesim%elemente%quad4s(jj)%area, &
                     & quad4_tse, &
                     & disp_quad4, &
                     & ntemps, &
                     & athTemp, &
                     & fesim%is_temperature, &
                     & fesim%is_quad4temp)

      deallocate(athTemp)

    else if (fesim%elemente%quad4s(jj)%propType == 2) then
      allocate(athTemp(6,fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%lay))
      athTemp = fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%ath
      athTemp(3,:) = 0.d0
      athTemp(5:6,:) = 0.d0

      call quad4_strainEnergy(fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%lay, &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%C(:,:,:), &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%T(:,:,:), &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%lth(:), &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%tth, &
                     & node_coords, &
                     & nip_quad8, &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%nop(:), &
                     & 91, &
                     & fesim%elemente%quad4s(jj)%area, &
                     & quad4_tse, &
                     & disp_quad4, &
                     & ntemps, &
                     & athTemp, &
                     & fesim%is_temperature, &
                     & fesim%is_quad4temp)

      deallocate(athTemp)
    else
      write(*,*) 'wrong property type for quad4-element',jj
      err_code=1
      goto 9999
    end if

    tse(fesim%elemente%quad4s(jj)%eid) = quad4_tse
  end do
! =================================================================================================
! Err 
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_strainEnergy_control'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_strainEnergy_control
