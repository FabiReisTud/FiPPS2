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
!> \file sol3_get_dof_is.f90
! =================================================================================================
!
!>  \brief      get the index sets which include free and constrained dof indices
!
!>  \details    get the index sets which include free and constrained dof indices
!
!>  \author     Fabian Reisener, WM, 2026
!
! =================================================================================================
subroutine sol3_get_dof_is(fesim,is_free,is_bc)
!
! =================================================================================================
!
! Include
!
#include "petsc/finclude/petscis.h"
  use petscis
  use fesimulation_typen
  use internals_typen
!
! =================================================================================================
!
! Data types
!
  implicit none
! Input
  type(fe_simulation),intent(in)  :: fesim
! Output
  IS, intent(out)                 :: is_free, is_bc
! Internal PETSC
  PetscInt                        :: nfree, nbc
  PetscInt, allocatable           :: freeList(:),bcList(:),bcmap(:,:)
  PetscErrorCode                  :: ierr
! Internal other
  integer                         :: ii,ii_free,ii_bc,jj
  integer                         :: err_code=0,rank
! =================================================================================================
!
! Initialisation
  nbc=0
  nfree=0
!
!
! =================================================================================================
!
! Calculation
  call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr); CHKERRQ(ierr)
  ! Write the map on 0
  allocate(bcmap(size(fesim%knoten%nodes),2))
  if (rank == 0) then
    nfree = size(fesim%knoten%nodes)
    do ii=1,size(fesim%knoten%nodes)
      bcmap(ii,1)=fesim%knoten%nodes(ii)%nid
      bcmap(ii,2)=0
      do jj=1,size(fesim%lasten%nodetemps)
        if (fesim%lasten%nodetemps(jj)%nid==bcmap(ii,1)) then
          bcmap(ii,2) = 1
          nbc   = nbc   + 1
          nfree = nfree - 1
          exit
        end if
      end do
    end do
  end if

  ! Allocate on all
  call MPI_Bcast(nfree, 1, MPI_INTEGER, 0, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
  call MPI_Bcast(nbc,   1, MPI_INTEGER, 0, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
  allocate(freeList(nfree), bcList(nbc))

  ! Write the free(index)List and the bc(index)List on 0
  if (rank ==0) then
    ii_free = 0
    ii_bc   = 0
    do ii = 1, size(bcmap, dim=1)
      if (bcmap(ii,2) == 0) then           ! If type is set to 0, that dof is free
        ii_free = ii_free + 1
        freeList(ii_free) = bcmap(ii,1) - 1 ! Shift to 0-based PETSc indexing from Node 1-based indices
      else
        ii_bc = ii_bc + 1
        bcList(ii_bc)     = bcmap(ii,1) - 1 ! Shift to 0-based PETSc indexing from Node 1-based indices
      end if
    end do
  end if

  ! Broadcast the indexLists
  call MPI_Bcast(freeList, nfree, MPI_INTEGER, 0, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
  call MPI_Bcast(bcList,   nbc,   MPI_INTEGER, 0, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
  ! Create the IndexSets on all proc
  call ISCreateGeneral(PETSC_COMM_WORLD, nfree, freeList, PETSC_COPY_VALUES, is_free, ierr); CHKERRQ(ierr)
  call ISCreateGeneral(PETSC_COMM_WORLD, nbc,   bcList,   PETSC_COPY_VALUES, is_bc,   ierr); CHKERRQ(ierr)
  write(*,*) 'nbc=',nbc

! Deallocate on all proc
  deallocate(freeList, bcList)
! =================================================================================================
!
! Error handling
!
9999 continue

if (err_code /= 0) then

   write(*,*)                      'An error occured in subroutine'
   write(*,*)                      'sol3_get_dof_is'
   write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
   write(*,*)                      'exit program '
   stop
end if

return
end subroutine
