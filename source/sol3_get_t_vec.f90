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
! =================================================================================================
!
!> @brief
!> subroutine for creating the global temperature vector t
!
!> @details
!> subroutine for creating the global temperature vector
!
!> @author Fabian Reisener, TU Dresden, WM 2026
!
! =================================================================================================
subroutine sol3_get_t_vec(fesim,Tf,Tc,is_free,is_bc)
use fesimulation_typen
#include "petsc/finclude/petscvec.h"
use petscvec
#include "petsc/finclude/petscis.h"
use petscis

implicit none

! Input
IS,intent(in)                       :: is_free,is_bc
! Input + Output
type(fe_simulation), intent(inout)  :: fesim
! Output
Vec, intent(out)                :: Tf, Tc
! Internal
PetscErrorCode                  :: ierr
PetscMPIInt                     :: rank
PetscInt                        :: ii, jj, node_id, tc_index, is_bc_size, is_free_size, found
PetscInt, pointer               :: bc_indices(:)
double precision                :: tVal
Vec                             :: T_full, Tc_view, Tf_view

! =================================================================================================
!
! Initialization
!
call MPI_Comm_rank(PETSC_COMM_WORLD, rank, ierr); CHKERRQ(ierr)

! Create Tf-Vector
! Create full-size temporary vector to extract conforming subvectors
call VecCreate(PETSC_COMM_WORLD, T_full, ierr); CHKERRQ(ierr)
call VecSetSizes(T_full, PETSC_DECIDE, fesim%num_nodes, ierr); CHKERRQ(ierr)
call VecSetFromOptions(T_full, ierr); CHKERRQ(ierr)
call VecSet(T_full, 0.0d0, ierr); CHKERRQ(ierr)

! Fill the full vector with current nodal temperatures
do ii=1,size(fesim%lasten%nodetemps)
    node_id = fesim%lasten%nodetemps(ii)%nid
    if (node_id /= 0) then
        call VecSetValue(T_full, node_id-1, fesim%lasten%nodetemps(ii)%temp, INSERT_VALUES, ierr); CHKERRQ(ierr)
    end if
end do
call VecAssemblyBegin(T_full, ierr); CHKERRQ(ierr)
call VecAssemblyEnd(T_full, ierr); CHKERRQ(ierr)

! Extract Tf (free DOFs)
call VecGetSubVector(T_full, is_free, Tf_view, ierr); CHKERRQ(ierr)
call VecDuplicate(Tf_view, Tf, ierr); CHKERRQ(ierr)
call VecCopy(Tf_view, Tf, ierr); CHKERRQ(ierr)
call VecRestoreSubVector(T_full, is_free, Tf_view, ierr); CHKERRQ(ierr)

! Extract Tc (constrained DOFs)
call VecGetSubVector(T_full, is_bc, Tc_view, ierr); CHKERRQ(ierr)
call VecDuplicate(Tc_view, Tc, ierr); CHKERRQ(ierr)
call VecCopy(Tc_view, Tc, ierr); CHKERRQ(ierr)
call VecRestoreSubVector(T_full, is_bc, Tc_view, ierr); CHKERRQ(ierr)

! Cleanup temporaries
call VecDestroy(T_full, ierr); CHKERRQ(ierr)
call VecDestroy(Tf_view, ierr); CHKERRQ(ierr)
call VecDestroy(Tc_view, ierr); CHKERRQ(ierr)

! Assemble Tf-vector
call VecAssemblyBegin(Tf, ierr); CHKERRQ(ierr)
call VecAssemblyEnd(Tf, ierr); CHKERRQ(ierr)

! Assemble Tc-vector
call VecAssemblyBegin(Tc, ierr); CHKERRQ(ierr)
call VecAssemblyEnd(Tc, ierr); CHKERRQ(ierr)

! View the vectors
!call VecView(Tf, PETSC_VIEWER_STDOUT_SELF, ierr); CHKERRQ(ierr)
!call VecView(Tc, PETSC_VIEWER_STDOUT_SELF, ierr); CHKERRQ(ierr)

return
end subroutine
