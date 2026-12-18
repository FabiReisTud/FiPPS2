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
  use globale_variablen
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
  PetscInt                        :: nnodes_global,nfree_local,nbc_local,mpisize,nid,nbc_global
  PetscInt, allocatable           :: freeList_local(:),bcList_local(:)
  PetscInt, allocatable           :: bcMap(:,:) ! Index==NID | Rank | 0/1 (free/bc)
  PetscErrorCode                  :: ierr
  PetscViewer                     :: viewer
! Internal other
  integer                         :: ii,ii_free,ii_bc,jj,jj_bc,jj_free
  integer                         :: err_code=0,rank
  logical                         :: writee=.false.
! =================================================================================================
!
! Initialisation
!
!
! =================================================================================================
!
! Calculation
  call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr); CHKERRQ(ierr) ! Get rank
  ! Get the size of local nodes on rank
  nnodes_global = size(fesim%knoten%nodes)
  allocate(bcMap(nnodes_global,2))
  bcMap(:,1) = mpi_node_proc_dist ! rank
  bcMap(:,2) = 0                  ! noBC
  do ii=1,size(fesim%lasten%nodetemps)
    nid = fesim%lasten%nodetemps(ii)%nid
    if (nid /= 0) then
      bcMap(nid,2) = 1            ! hasBC
    end if
  end do

  nfree_local = count((bcMap(:,1)==rank) .and. (bcMap(:,2)==0))
    nbc_local = count((bcMap(:,1)==rank) .and. (bcMap(:,2)==1))
  allocate(freeList_local(nfree_local))
  allocate(bcList_local(nbc_local))

  ! Iter through bcMap and indices write to local lists
  jj_free= 1
  jj_bc  = 1
  do ii=1,size(bcMap,dim=1)
    if (bcMap(ii,1)==rank) then
      if (bcMap(ii,2)==0) then
        freeList_local(jj_free) = ii - 1
        jj_free = jj_free + 1
      else if (bcMap(ii,2)==1) then
        bcList_local(jj_bc) = ii - 1
        jj_bc = jj_bc + 1
      end if
    end if
  end do
  ! Create the IndexSets
  call ISCreateGeneral(PETSC_COMM_WORLD, nfree_local, freeList_local, PETSC_COPY_VALUES, is_free, ierr); CHKERRQ(ierr)
  call ISCreateGeneral(PETSC_COMM_WORLD, nbc_local, bcList_local, PETSC_COPY_VALUES, is_bc, ierr); CHKERRQ(ierr)

  ! Check, that at least 1 temperature boundary conditions is defined
  call ISGetSize(is_bc,nbc_global,ierr); CHKERRQ(ierr)
  if (nbc_global < 1) then
    write(*,*) 'No temperature boundary condition has been defined for thermal simulation.'
    err_code = 1
    goto 9999
  end if

  ! Deallocate on all proc
  deallocate(freeList_local)
  deallocate(bcList_local)
  deallocate(bcMap)

  if (writee) then
    ! Export is_bc
    call PetscViewerASCIIOpen(PETSC_COMM_WORLD, 'IS_bc.txt', viewer, ierr)
    call ISView(is_bc,viewer,ierr)
    call PetscViewerDestroy(viewer, ierr)

    ! Export is_free
    call PetscViewerASCIIOpen(PETSC_COMM_WORLD, 'IS_free.txt', viewer, ierr)
    call ISView(is_free,viewer,ierr)
    call PetscViewerDestroy(viewer, ierr)
  end if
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
