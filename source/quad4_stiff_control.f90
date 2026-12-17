!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
!  This file is part of FiPPS².
!
! =================================================================================================
!
!> @brief
!> control subroutine for computing element stiffness matrix for four-node
!> shell element and assemble it to the total stiffness matrix
!
! =================================================================================================
subroutine quad4_stiff_control (fesim, KaaS)
! =================================================================================================
! Use
  use konstanten
  use fesimulation_typen
  use globale_variablen

#include "petsc/finclude/petscmat.h"
  use petscmat
! =================================================================================================
! Data types
  implicit none

  type(fe_simulation)                     :: fesim
  Mat                                     :: KaaS

  double precision, dimension(24,24)      :: quad4_K
  double precision, dimension(4,3)        :: node_coords
  double precision                        :: area, areaWeight
  double precision                        :: E, nue, fac
  integer                                 :: kk, jj, facI
  integer                                 :: err_code=0
  PetscMPIInt                             :: rank
  PetscErrorCode                          :: ierr
  double precision, dimension(6,6,1)      :: CTemp, TTemp
  double precision, dimension(1)          :: lthTemp
  integer, dimension(1)                   :: nopTemp
! =================================================================================================
! Calculation
  facI = 1

  call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr); CHKERRQ(ierr)


  do jj=1,size(fesim%elemente%quad4s,1)
    if (mpi_quad4_proc_dist(jj) .NE. rank) cycle

    if (textoutput == .true. .and. jj == facI*100) then
      write(*,*) 'aktuelles Quad4-Element: ', facI*100
      facI = facI+1
    end if

    do kk = 1,4
      node_coords(kk,1:3) = fesim%knoten%nodes(fesim%elemente%quad4s(jj)%nids(kk))%coords(1:3)
    end do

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

      call quad4_stiff(1, &
                     & CTemp, &
                     & TTemp, &
                     & lthTemp, &
                     & fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%mt, &
                     & E, &
                     & node_coords, &
                     & nip_quad8, &
                     & nopTemp, &
                     & 93, &
                     & fesim%elemente%quad4s(jj)%area, &
                     & jj, &
                     & fesim%elemente%quad4s(jj)%eid, &
                     & quad4_K)

    else if (fesim%elemente%quad4s(jj)%propType == 2) then
      call quad4_stiff(fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%lay, &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%C(:,:,:), &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%T(:,:,:), &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%lth(:), &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%tth, &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%penaltyStiffness, &
                     & node_coords, &
                     & nip_quad8, &
                     & fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%nop(:), &
                     & 91, &
                     & fesim%elemente%quad4s(jj)%area, &
                     & jj, &
                     & fesim%elemente%quad4s(jj)%eid, &
                     & quad4_K)
    else
      write(*,*) 'wrong property type for quad4-element',jj
      err_code=1
      goto 9999
    end if

    area = fesim%elemente%quad4s(jj)%area

    if (fesim%elemente%quad4s(jj)%propType == 1) then
      areaWeight = fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%areaWeight
      fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%weight = fesim%eigenschaften%pshells(fesim%elemente%quad4s(jj)%int_pid)%weight + area*areaWeight
    else if (fesim%elemente%quad4s(jj)%propType == 2) then
      areaWeight = fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%areaWeight
      fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%weight = fesim%eigenschaften%pcomps(fesim%elemente%quad4s(jj)%int_pid)%weight + area*areaWeight
    end if

    call assemble_aa (fesim, 4, fesim%elemente%quad4s(jj)%nids(1:4), quad4_K, KaaS)
  end do
! =================================================================================================
! Error handling
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_stiff_control'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_stiff_control
