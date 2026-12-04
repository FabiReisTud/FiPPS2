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
!> control subroutine for computing element conduction matrix for quadratic
!> 20-node solid element and assemble it to the total
!> stiffness matrix
!
!> @details
!> subroutine calculates the element conduction matrix for quadratic 20-node
!> solid element and assembles it to the total stiffness matrix
!
!> @author Fabian Reisener, TU Dresden, WM 2026
!
! =================================================================================================
subroutine sol3_get_c_mat(fesim,C)
! =================================================================================================
! Use
!
use fesimulation_typen
use globale_variablen
!
! =================================================================================================
!
! Include
!
#include "petsc/finclude/petscmat.h"
use petscmat
!
! =================================================================================================
!
implicit none
!
! =================================================================================================
!
! Interfaces
interface
  subroutine sol3_tsolid20_cond(fesim, node_coords, node_ids, lsolid20Num, elemNum, k, C_elem)
    use integration_schemes
    use fesimulation_typen
    implicit none
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(20,3)
    integer, intent(in)                  :: node_ids(20)
    integer, intent(in)                  :: lsolid20Num, elemNum
    type(thermal_curve_type), intent(in) :: k
    double precision, intent(out)        :: C_elem(20,20)
  end subroutine sol3_tsolid20_cond

  subroutine sol3_tshell8_cond(fesim,node_coords,node_ids,tshell8Num,elemNum,k,thickness,tshell8_C)
    use integration_schemes
    use fesimulation_typen
    implicit none
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(8,3), thickness
    integer, intent(in)                  :: node_ids(8)
    integer, intent(in)                  :: tshell8Num, elemNum
    type(thermal_curve_type), intent(in) :: k
    double precision, intent(out), dimension(8,8)   :: tshell8_C
  end subroutine sol3_tshell8_cond

  subroutine sol3_tbeam2_cond(fesim,node_coords,node_ids,beam2Num,elemNum,k,c_elem)
    ! Use
    use integration_schemes
    use fesimulation_typen
    ! Input
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(2,3)  !< nodal coordinates of element nodes
    integer, intent(in)                  :: node_ids(2)       !< node-ids
    integer, intent(in)                  :: beam2Num           !< index of the beam2 element in fesim%elemente%beam2s
    integer, intent(in)                  :: elemNum           !< element number (eid)
    type(thermal_curve_type), intent(in) :: k                  !< thermal curve of element
    ! Output
    double precision, intent(out), dimension(2,2) :: c_elem !< 2x2-Element conduction matrix
  end subroutine
end interface
! =================================================================================================
!
! Data types
!
! Input
!
type(fe_simulation), intent(in)         :: fesim
!
! Output
!
Mat,intent(out)                 :: C !< C
!
! Input + Output
!
!
! Internal
!
integer, allocatable                :: node_ids (:)
double precision, allocatable       :: node_coords (:,:)
double precision, allocatable       :: c_elem (:,:)

integer                             :: ii,jj, kk,ll,e,lsolid20Num,quad8Num,beam2Num,elemNum=0
PetscInt                            :: nnodes_per_elem,nnodes_global,mpc_size
PetscInt                            :: d_nz,o_nz
PetscInt, allocatable               :: d_nnz(:), o_nnz(:)
integer                             :: err_code=0
integer                             :: pid, tmidid
type(thermal_curve_type)            :: k
double precision                    :: t

!MPC
PetscReal                           :: mpc_pen,self_mpc_pen
PetscInt                            :: max_mpc_size
PetscInt,allocatable                :: a_indices(:)
PetscReal,allocatable               :: a_vals(:),arr_penalty(:,:)


logical,allocatable                 :: s_id_seen(:) ! keeps track of whether an s_id has already had its m_ids added to its d_nnz-entry

PetscMPIInt                         :: rank
PetscErrorCode                      :: ierr
!
! =================================================================================================
!
! Initialisation
mpc_pen=0.d0
self_mpc_pen=0.d0
!
!
! =================================================================================================
!
! Calculation
!
call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr); CHKERRQ(ierr)

! Estimate size of nonzeros
nnodes_per_elem=20
nnodes_global = size(fesim%knoten%nodes)
allocate(d_nnz(nnodes_global), o_nnz(nnodes_global),s_id_seen(nnodes_global))
d_nz  = min(50,nnodes_global) ! Neighborhood of 5x5x5 nodes - 1
d_nnz = d_nz
!s_id_seen = .FALSE.
!! Add mpcs to estimate
!do ii=1,size(fesim%randbedingungen%mpcs)
!  if (mpi_mpc_proc_dist(ii) .NE. rank) cycle
!  if (.not. s_id_seen(fesim%randbedingungen%mpcs(ii)%dependend%nid)) then
!    s_id_seen(fesim%randbedingungen%mpcs(ii)%dependend%nid) = .true.
!    mpc_size = size(fesim%randbedingungen%mpcs(ii)%independend) + 1
!    d_nnz(fesim%randbedingungen%mpcs(ii)%dependend%nid) = d_nnz(fesim%randbedingungen%mpcs(ii)%dependend%nid) + mpc_size ! Add an entry for each independent in the row of the dependent
!    do jj=1,size(fesim%randbedingungen%mpcs(ii)%independend)
!      d_nnz(fesim%randbedingungen%mpcs(ii)%independend(jj)%nid) = d_nnz(fesim%randbedingungen%mpcs(ii)%independend(jj)%nid) + mpc_size  ! Add one entry in the row of indep for the dep
!    end do
!  end if
!end do

o_nz  = d_nz  ! effectively ignored for single-process-run
o_nnz = d_nnz ! effectively ignored for single-process-run


! Create global conductivity matrix C
call MatCreateAIJ(PETSC_COMM_WORLD, &
                  PETSC_DECIDE, PETSC_DECIDE, &
                  nnodes_global, nnodes_global, &
                  d_nz, d_nnz, &
                  o_nz, o_nnz, &
                  C, ierr); CHKERRQ(ierr)
call MatSetOption(C, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE, ierr); CHKERRQ(ierr) ! Throw an error, if a MalAllocation occurs (shouldnt happen)
! Iter through all the elements
! Solid20s
allocate(node_ids(20),node_coords(20,3),c_elem(20,20))
do jj = 1,size(fesim%elemente%lsolid20s,1)
    if (mpi_lsolid20_proc_dist(jj) .NE. rank) cycle
    lsolid20Num = fesim%elemente%lsolid20s(jj)%eid
    pid = fesim%elemente%lsolid20s(jj)%pid ! PropertyID des Elements
    tmidid = fesim%thermal%propthermals(pid)%tmidid ! ID des Thermischen Materials initialisieren
    if (tmidid .EQ. 0) then
       write(*,*) 'for lsolid20 number:                  ', lsolid20Num
       write(*,*) 'element number:                       ', elemNum
       write(*,*) 'the thermal material could not be found'
       err_code = 2
       goto 9999
    end if

    k = fesim%thermal%materials_td(tmidid)%k! Wärmeleitkoeffizientenkurve holen

    ! Get node_ids and node_coords
    do ii=1,20
        node_ids(ii) = fesim%elemente%lsolid20s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do

    ! Get local tsolid20_C-Matrix
    call sol3_tsolid20_cond(fesim,node_coords,node_ids,lsolid20Num,elemNum,k,c_elem)

    ! Get penalty
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))

    ! Set values in petsc matrix
    call MatSetValues(C,20,node_ids-1,20,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
end do
deallocate(node_ids,node_coords,c_elem)
! QUAD8s
allocate(node_ids(8),node_coords(8,3),c_elem(8,8))
do jj = 1,size(fesim%elemente%quad8s,1)
    if (mpi_quad8_proc_dist(jj) .NE. rank) cycle
    quad8Num = fesim%elemente%quad8s(jj)%eid
    pid = fesim%elemente%quad8s(jj)%pid ! PropertyID des Elements
    tmidid = fesim%thermal%propthermals(pid)%tmidid ! ID des Thermischen Materials initialisieren
    if (tmidid .EQ. 0) then
       write(*,*) 'for lsolid20 number:                  ', lsolid20Num
       write(*,*) 'element number:                       ', elemNum
       write(*,*) 'the thermal material could not be found'
       err_code = 2
       goto 9999
    end if

    k = fesim%thermal%materials_td(tmidid)%k! Wärmeleitkoeffizientenkurve holen
    t = fesim%eigenschaften%pshells(pid)%mt

    ! Get node_ids and node_coords
    do ii=1,8
        node_ids(ii) = fesim%elemente%quad8s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do

    ! Get local tshell8_C-Matrix
    call sol3_tshell8_cond(fesim,node_coords,node_ids,quad8Num,elemNum,k,t,c_elem)

    ! Get penalty! Get penalty
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))

    ! Set values in petsc matrix
    call MatSetValues(C,8,node_ids-1,8,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
end do
deallocate(node_ids,node_coords,c_elem)

! BEAM2s
allocate(node_ids(2),node_coords(2,3),c_elem(2,2))
do jj=1,size(fesim%elemente%beam2s,1)
    if (mpi_beam2_proc_dist(jj) .NE. rank) cycle
    beam2Num = fesim%elemente%beam2s(jj)%eid
    pid = fesim%elemente%beam2s(jj)%pid ! PropertyID des Elements
    tmidid = fesim%thermal%propthermals(pid)%tmidid ! ID des Thermischen Materials initialisieren
    if (tmidid .EQ. 0) then
       write(*,*) 'for lsolid20 number:                  ', lsolid20Num
       write(*,*) 'element number:                       ', elemNum
       write(*,*) 'the thermal material could not be found'
       err_code = 2
       goto 9999
    end if

    k = fesim%thermal%materials_td(tmidid)%k! Wärmeleitkoeffizientenkurve holen

    ! Get node_ids and node_coords
    do ii=1,2
        node_ids(ii) = fesim%elemente%beam2s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do
    ! Get local tbeam2_C-Matrix
    call sol3_tbeam2_cond(fesim,node_coords,node_ids,beam2Num,elemNum,k,c_elem)

    ! Get penalty! Get penalty
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))

    ! Set values in petsc matrix
    call MatSetValues(C,2,node_ids-1,2,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
end do
deallocate(node_ids,node_coords,c_elem)

! Set the global mpc_pen to the max of self_mpc_pen from all ranks
! Wait for all processes to reach this point
call MPI_Barrier(PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
call MPI_Allreduce(self_mpc_pen, mpc_pen, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)

!! Add Penalty-MPC-contributions to the C-Matrix
!! For now, this is only done on rank 0, since the number of mpcs is usually pretty small
if (rank == 0) then
  write(*,*) 'Adding the Penalty-MPC-Contributions to the C-Matrix'
  mpc_pen = mpc_pen * 10000 ! increase max element stiffness by xxx
  s_id_seen = .false.
  ! Determine max mpc size
  max_mpc_size = 1
  do ii = 1, size(fesim%randbedingungen%mpcs)
    max_mpc_size = max(max_mpc_size, size(fesim%randbedingungen%mpcs(ii)%independend) + 1)
  end do
  ! Allocate
  allocate(a_vals(max_mpc_size), a_indices(max_mpc_size), arr_penalty(max_mpc_size, max_mpc_size))

  ! Iter through all mpcs
  do ii=1,size(fesim%randbedingungen%mpcs)
    if (.not. s_id_seen(fesim%randbedingungen%mpcs(ii)%dependend%nid)) then
      s_id_seen(fesim%randbedingungen%mpcs(ii)%dependend%nid) = .true.
      mpc_size = size(fesim%randbedingungen%mpcs(ii)%independend) + 1
      a_vals(1:mpc_size) = 0.d0
      a_indices(1:mpc_size) = 0
      arr_penalty(1:mpc_size, 1:mpc_size) = 0.d0

      a_vals(1) = fesim%randbedingungen%mpcs(ii)%dependend%fac
      a_indices(1) = fesim%randbedingungen%mpcs(ii)%dependend%nid

      do jj=1,size(fesim%randbedingungen%mpcs(ii)%independend)
        a_indices(jj+1) = fesim%randbedingungen%mpcs(ii)%independend(jj)%nid
        a_vals(jj+1)    = fesim%randbedingungen%mpcs(ii)%independend(jj)%fac
      end do
      a_indices = a_indices - 1 ! Set to 0-based indices for petsc

      arr_penalty(1:mpc_size,1:mpc_size) = mpc_pen *  spread(a_vals(1:mpc_size), dim=2, ncopies=mpc_size) * &
                                                        spread(a_vals(1:mpc_size), dim=1, ncopies=mpc_size)

      call MatSetValues(C, mpc_size, a_indices(1:mpc_size), mpc_size, a_indices(1:mpc_size), arr_penalty(1:mpc_size, 1:mpc_size), ADD_VALUES, ierr); CHKERRQ(ierr)
    end if
  end do
  deallocate(a_vals,a_indices,arr_penalty)
  write(*,*) 'Finished the Penalty-MPC-Contributions to the C-Matrix'
end if

! Finalize global assembly
! Wait for all processes to reach this point
call MPI_Barrier(PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)
call MatAssemblyBegin(C, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
call MatAssemblyEnd(C, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
!
! Cleanup
deallocate(d_nnz, o_nnz)

! =================================================================================================
!
! Error handling
!
9999 continue

if (err_code /= 0) then

   write(*,*)                      'An error occured in subroutine'
   write(*,*)                      'tsolid20_cond_control'
   write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
   write(*,*)                      'exit program '
   stop

end if

return

end subroutine
