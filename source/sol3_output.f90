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
!> \file sol3_output_vtk.f90
! =================================================================================================
!
!>  \brief      subroutine for writing quantities of thermal solution to vtk
!
!>  \details    subroutine for writing quantities of thermal solution to vtk
!
!>  \author     Fabian Reisener, WM, 2026
!
! =================================================================================================
subroutine sol3_output(fesim,Tf,Tc,is_free,is_bc)
!
! =================================================================================================
!
! Include
!
use fesimulation_typen
use vtk_variablen
#include "petsc/finclude/petscksp.h"
  use petscksp
#include "petsc/finclude/petscvec.h"
use petscvec
#include "petsc/finclude/petscis.h"
use petscis
!
! =================================================================================================
!
! Data types
!
implicit none
! Input + Output
type(fe_simulation),intent(inout)   :: fesim
! Input
Vec,intent(in)                      :: Tc,Tf
IS,intent(in)                       :: is_free,is_bc
! Output
! Internal
Vec                                 :: T,T_all
PetscScalar,pointer                 :: T_all_read(:)
PetscInt                            :: T_all_size
PetscMPIInt                         :: rank
PetscErrorCode                      :: ierr
integer                             :: ii
PetscViewer                         :: viewer
PetscInt                            :: size_bc,size_free,size_all
PetscInt                            :: first_bc, last_bc
PetscInt                            :: first_free, last_free
IS                                  :: is_stride_bc, is_stride_free
VecScatter                          :: scatter_bc, scatter_free, scatter_all
character(100)                      :: fname
double precision                    :: eps
logical                             :: writee = .false.
!
! =================================================================================================
!
! Calculation
call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr); CHKERRQ(ierr)
! Create the global vector T
call VecCreate(PETSC_COMM_WORLD, T, ierr); CHKERRQ(ierr)
call VecSetSizes(T, PETSC_DECIDE, fesim%num_nodes, ierr); CHKERRQ(ierr)
call VecSetFromOptions(T, ierr); CHKERRQ(ierr)

! Get sizes of ISs
! Constrained temperatures
call ISGetLocalSize(is_bc, size_bc, ierr); CHKERRQ(ierr)
call VecGetOwnershipRange(Tc, first_bc, last_bc, ierr); CHKERRQ(ierr)
call ISCreateStride(PETSC_COMM_WORLD, size_bc, first_bc, 1,is_stride_bc, ierr); CHKERRQ(ierr)
call VecScatterCreate(Tc, is_stride_bc, T, is_bc,scatter_bc, ierr); CHKERRQ(ierr)
call VecScatterBegin(scatter_bc, Tc, T, INSERT_VALUES,SCATTER_FORWARD, ierr); CHKERRQ(ierr)
call VecScatterEnd(scatter_bc, Tc, T, INSERT_VALUES,SCATTER_FORWARD, ierr); CHKERRQ(ierr)
call VecScatterDestroy(scatter_bc, ierr); CHKERRQ(ierr)

! Free temperatures
call ISGetLocalSize(is_free, size_free, ierr); CHKERRQ(ierr)
call VecGetOwnershipRange(Tf, first_free, last_free, ierr); CHKERRQ(ierr)
call ISCreateStride(PETSC_COMM_WORLD, size_free, first_free, 1,is_stride_free, ierr); CHKERRQ(ierr)
call VecScatterCreate(Tf, is_stride_free, T, is_free,scatter_free, ierr); CHKERRQ(ierr)
call VecScatterBegin(scatter_free, Tf, T, INSERT_VALUES,SCATTER_FORWARD, ierr); CHKERRQ(ierr)
call VecScatterEnd(scatter_free, Tf, T, INSERT_VALUES,SCATTER_FORWARD, ierr); CHKERRQ(ierr)
call VecScatterDestroy(scatter_free, ierr); CHKERRQ(ierr)

! Move the temperature to the old temperature in the thermal state
if (fesim%thermal%iteration==1) then
    fesim%thermal%temperature_old = fesim%thermal%tref
else
    fesim%thermal%temperature_old = fesim%thermal%temperature
end if

! Gather the T-vector from all ranks on all ranks and write it to their thermal states
call VecScatterCreateToAll(T, scatter_all, T_all, ierr); CHKERRQ(ierr)
call VecScatterBegin(scatter_all, T, T_all, INSERT_VALUES,SCATTER_FORWARD, ierr); CHKERRQ(ierr)
call VecScatterEnd(scatter_all, T, T_all, INSERT_VALUES,SCATTER_FORWARD, ierr); CHKERRQ(ierr)
call VecScatterDestroy(scatter_all,ierr); CHKERRQ(ierr)
call VecGetSize(T_all, T_all_size, ierr); CHKERRQ(ierr)

call VecGetArrayF90(T_all,T_all_read,ierr); CHKERRQ(ierr)
fesim%thermal%temperature(1:fesim%num_nodes) = T_all_read(1:fesim%num_nodes)
call VecRestoreArrayF90(T_all,T_all_read,ierr); CHKERRQ(ierr)
call VecDestroy(T_all,ierr); CHKERRQ(ierr)
!!!!! Check for Convergence
if (.NOT. fesim%thermal%iterative) then
    fesim%thermal%successful = .TRUE.
else if (fesim%thermal%iterative .AND. fesim%thermal%iteration>1) then
    if (rank==0) then ! only run eps-calculation on 0
      eps = dot_product(fesim%thermal%temperature - fesim%thermal%temperature_old,fesim%thermal%temperature - fesim%thermal%temperature_old)
      eps = eps / dot_product(fesim%thermal%temperature_old,fesim%thermal%temperature_old)
      write(*,*) 'Thermal temperature change norm=',eps
      write(*,*) '                      Tolerance=',fesim%thermal%tolerance
    end if
    ! Broadcast
    call MPI_Bcast(eps, 1, MPI_DOUBLE_PRECISION, 0, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
    if (eps < fesim%thermal%tolerance) then
      fesim%thermal%successful = .TRUE.
    end if
elseif (fesim%thermal%iterative .EQ. .FALSE.) then
    fesim%thermal%successful = .TRUE.
end if

!!!!! Determine the new vectors, apply relaxation
if (fesim%thermal%successful .EQ. .FALSE. .AND. fesim%thermal%iteration>10) then ! If not successful, apply relaxation
    fesim%thermal%temperature = fesim%thermal%relaxation * fesim%thermal%temperature_old + (1 - fesim%thermal%relaxation) * fesim%thermal%temperature
end if

!!!!! Output to VTK
if (writee .and. rank==0) then
    write(fname, '("output_thermal_", I0, ".vtk")') fesim%thermal%iteration
    write(*,*)'Writing separate output file for thermal simulation ',fname
    call vtkoutprep(fname)               ! VTK-Datei öffnen und vorbereiten
    call vtkoutmesh(fesim)                              ! Write mesh
    ! Write T_new to the VTK
    call vtkoutpointscalar(fesim%thermal%temperature, fesim%num_nodes, 'temperature')
    call vtkoutpointscalar(fesim%thermal%temperature_old, fesim%num_nodes, 'temperature_old')
end if

! Cleanup
call VecDestroy(T,ierr); CHKERRQ(ierr)
call VecDestroy(T_all,ierr); CHKERRQ(ierr)
call ISDestroy(is_stride_free,ierr); CHKERRQ(ierr)
call ISDestroy(is_stride_bc,ierr); CHKERRQ(ierr)

end subroutine
