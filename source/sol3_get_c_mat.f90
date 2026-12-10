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
#include "petsc/finclude/petscvec.h"
use petscvec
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

Vec                                 :: layout_vec
PetscInt                            :: first_local, last_local
PetscInt                            :: nlocal, nremote,rstart, rend, cstart, cend
double precision                    :: mat_info(MAT_INFO_SIZE)

logical,allocatable                 :: s_id_seen(:) ! keeps track of whether an s_id has already had its m_ids added to its d_nnz-entry
logical                             :: t_found, k_found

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

! == ndof
nnodes_global = size(fesim%knoten%nodes)
! Determine PETSc ownership range with a temporary vector
call VecCreate(PETSC_COMM_WORLD, layout_vec, ierr); CHKERRQ(ierr)
call VecSetSizes(layout_vec, PETSC_DECIDE, nnodes_global, ierr); CHKERRQ(ierr)
call VecSetFromOptions(layout_vec, ierr); CHKERRQ(ierr)
call VecGetOwnershipRange(layout_vec, first_local, last_local, ierr); CHKERRQ(ierr)
call VecDestroy(layout_vec, ierr); CHKERRQ(ierr)

! Allocate preallocation arrays for LOCAL rows only
nlocal = count(mpi_node_proc_dist == rank) ! number of local nodes is set according to the mpi_node_proc_map
nremote = nnodes_global - nlocal
allocate(d_nnz(nlocal), o_nnz(nlocal), s_id_seen(nnodes_global))

! Estimate element, convection and MPC contributions
call sol3_estimate_c_nnz(fesim)
o_nz  = 0
d_nz = 0

! Create global conductivity matrix C
call MatCreateAIJ(PETSC_COMM_WORLD, &
                  PETSC_DECIDE, PETSC_DECIDE, &
                  nnodes_global, nnodes_global, &
                  d_nz, d_nnz, &
                  o_nz, o_nnz, &
                  C, ierr); CHKERRQ(ierr)
call MatSetOption(C, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE, ierr); CHKERRQ(ierr)  ! Throw an error, if a MalAllocation occurs (shouldnt happen)
call MatSetOption(C, MAT_NO_OFF_PROC_ENTRIES, PETSC_FALSE, ierr); CHKERRQ(ierr)          ! Throw an error if values are inserted into C at another rank

call MatGetOwnershipRange(C, rstart, rend, ierr); CHKERRQ(ierr)
call MatGetOwnershipRangeColumn(C, cstart, cend, ierr); CHKERRQ(ierr)

! Iter through all the elements
! Solid20s
allocate(node_ids(20),node_coords(20,3),c_elem(20,20))
do jj = 1,size(fesim%elemente%lsolid20s,1)
    if (mpi_lsolid20_proc_dist(jj) .NE. rank) cycle
    lsolid20Num = fesim%elemente%lsolid20s(jj)%eid
    pid = fesim%elemente%lsolid20s(jj)%pid ! PropertyID des Elements
    tmidid = 0
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        exit
      end if
    end do
    tmidid = fesim%thermal%propthermals(pid)%tmidid ! ID des Thermischen Materials initialisieren
    if (tmidid .EQ. 0) then
       write(*,*) 'for quad8 number:                  ', quad8Num
       write(*,*) 'could not find property number:    ',pid
       err_code = 2
       goto 9999
    end if

    k_found = .false.
    do ii=1,size(fesim%thermal%materials_td)
      if (fesim%thermal%materials_td(ii)%mid==tmidid) then
        k = fesim%thermal%materials_td(ii)%k
        k_found = .true.
        exit
      end if
    end do
    if (.not. k_found) then
      write(*,*) 'for quad8 number:                     ', quad8Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find any thermal mat w nr.: ',tmidid
      err_code = 2
      goto 9999
    end if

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
    tmidid = 0
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        exit
      end if
    end do
    tmidid = fesim%thermal%propthermals(pid)%tmidid ! ID des Thermischen Materials initialisieren
    if (tmidid .EQ. 0) then
       write(*,*) 'for quad8 number:                  ', quad8Num
       write(*,*) 'could not find property number:    ',pid
       err_code = 2
       goto 9999
    end if

    k_found = .false.
    do ii=1,size(fesim%thermal%materials_td)
      if (fesim%thermal%materials_td(ii)%mid==tmidid) then
        k = fesim%thermal%materials_td(ii)%k
        k_found = .true.
        exit
      end if
    end do
    if (.not. k_found) then
      write(*,*) 'for quad8 number:                     ', quad8Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find any thermal mat w nr.: ',tmidid
      err_code = 2
      goto 9999
    end if

    ! Determine the thickness
    t = 0.d0
    t_found = .false.
    ! Check first, if index of property == pid, this would be the case if only pshells were defined
    if (fesim%eigenschaften%pshells(pid)%pid == pid) then
      t = fesim%eigenschaften%pshells(pid)%mt
      t_found = .true.
    end if
    ! If pshells(pid)%pid /= pid, check all pshells
    if (.not. t_found) then
      do ii=1,size(fesim%eigenschaften%pshells)
        if (fesim%eigenschaften%pshells(ii)%pid==pid) then
          t = fesim%eigenschaften%pshells(ii)%mt
          t_found = .true.
          exit
        end if
      end do
    end if
    ! Next, check all pcomps
    if (.not. t_found) then
      do ii=1,size(fesim%eigenschaften%pcomps)
        if (fesim%eigenschaften%pcomps(ii)%pid==pid) then
          t = fesim%eigenschaften%pcomps(ii)%tth
          write(*,*) 'fesim%eigenschaften%pcomps(ii)%pid==pid'
          t_found = .true.
          exit
        end if
      end do
    end if
    ! error handling
    if (.not. t_found) then
       write(*,*) 'for quad8 number:                  ', quad8Num
       write(*,*) 'with property number:              ',pid
       write(*,*) 'the the shell thickness could not be found'
       err_code = 2
       goto 9999
    end if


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
    tmidid = 0
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        exit
      end if
    end do
    if (tmidid .EQ. 0) then
       write(*,*) 'for quad8 number:                  ', quad8Num
       write(*,*) 'could not find property number:    ',pid
       err_code = 2
       goto 9999
    end if

    k_found = .false.
    do ii=1,size(fesim%thermal%materials_td)
      if (fesim%thermal%materials_td(ii)%mid==tmidid) then
        k = fesim%thermal%materials_td(ii)%k
        k_found = .true.
        exit
      end if
    end do
    if (.not. k_found) then
      write(*,*) 'for quad8 number:                     ', quad8Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find any thermal mat w nr.: ',tmidid
      err_code = 2
      goto 9999
    end if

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
call MatAssemblyBegin(C, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
call MatAssemblyEnd(C, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
! MatInfo
!call MatGetInfo(C, MAT_LOCAL, mat_info, ierr); CHKERRQ(ierr)
!write(*,*) 'Rank:        ', rank
!write(*,*) 'Matrix mallocs: ', mat_info(MAT_INFO_MALLOCS)
!write(*,*) 'Allocated NZ:   ', mat_info(MAT_INFO_NZ_ALLOCATED)
!write(*,*) 'Used NZ:        ', mat_info(MAT_INFO_NZ_USED)
!write(*,*) 'Unused NZ:      ', mat_info(MAT_INFO_NZ_UNNEEDED)
! Cleanup
deallocate(d_nnz, o_nnz, s_id_seen)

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

contains

! =================================================================================================
! Estimate the number of diagonal and off-diagonal nonzeros per local row.
!
! All element and MPC connectivities are considered on every rank.
! This is intentional: an element assigned to another rank can still
! contribute entries to rows owned by this rank.
!
! The estimator counts contributions rather than maintaining a global
! sparse adjacency structure. Consequently, duplicate entries can be
! counted more than once. The result is a safe upper bound, capped by
! the maximum possible number of columns in each block.
!
! =================================================================================================
subroutine sol3_estimate_c_nnz(fesim)

    implicit none

    type(fe_simulation), intent(in) :: fesim

    integer                         :: ii_est, jj_est
    integer                         :: conv_nodes(8)
    integer, allocatable            :: mpc_nodes(:)
    PetscInt                        :: mpc_size_est
    PetscInt                        :: max_mpc_size_est

    ! Initialize counts
    d_nnz = 0
    o_nnz = 0

    ! =============================================================================================
    ! 1. SOLID20 elements
    ! =============================================================================================

    do ii_est = 1, size(fesim%elemente%lsolid20s)

        call count_block(fesim%elemente%lsolid20s(ii_est)%nids)

    end do

    ! =============================================================================================
    ! 2. QUAD8 elements
    ! =============================================================================================

    do ii_est = 1, size(fesim%elemente%quad8s)

        call count_block(fesim%elemente%quad8s(ii_est)%nids)

    end do

    ! =============================================================================================
    ! 3. BEAM2 elements
    ! =============================================================================================

    do ii_est = 1, size(fesim%elemente%beam2s)

        call count_block(fesim%elemente%beam2s(ii_est)%nids)

    end do

    ! =============================================================================================
    ! 4. Convection boundary conditions
    !
    ! sol3_get_q_vec adds an 8x8 matrix for every convection boundary.
    ! =============================================================================================

    do ii_est = 1, size(fesim%thermal%convections)

        conv_nodes(1) = fesim%thermal%convections(ii_est)%nid1
        conv_nodes(2) = fesim%thermal%convections(ii_est)%nid2
        conv_nodes(3) = fesim%thermal%convections(ii_est)%nid3
        conv_nodes(4) = fesim%thermal%convections(ii_est)%nid4
        conv_nodes(5) = fesim%thermal%convections(ii_est)%nid5
        conv_nodes(6) = fesim%thermal%convections(ii_est)%nid6
        conv_nodes(7) = fesim%thermal%convections(ii_est)%nid7
        conv_nodes(8) = fesim%thermal%convections(ii_est)%nid8

        call count_block(conv_nodes)

    end do

    ! =============================================================================================
    ! 5. MPC penalty contributions
    !
    ! Each MPC adds a dense matrix of size:
    !
    !     (1 + number of independent nodes) x (1 + number of independent nodes)
    !
    ! The dependent and independent nodes are therefore all mutually coupled.
    !
    ! The s_id_seen logic deliberately mirrors the current MPC assembly:
    ! only the first MPC encountered for a dependent node is inserted.
    ! =============================================================================================

    s_id_seen = .false.

    ! Determine maximum MPC size
    max_mpc_size_est = 1

    do ii_est = 1, size(fesim%randbedingungen%mpcs)

        max_mpc_size_est = max(max_mpc_size_est, &
            size(fesim%randbedingungen%mpcs(ii_est)%independend) + 1)

    end do

    allocate(mpc_nodes(max_mpc_size_est))

    do ii_est = 1, size(fesim%randbedingungen%mpcs)

        if (.not. s_id_seen(fesim%randbedingungen%mpcs(ii_est)%dependend%nid)) then

            s_id_seen(fesim%randbedingungen%mpcs(ii_est)%dependend%nid) = .true.

            mpc_size_est = size(fesim%randbedingungen%mpcs(ii_est)%independend) + 1

            ! Dependent node
            mpc_nodes(1) = fesim%randbedingungen%mpcs(ii_est)%dependend%nid

            ! Independent nodes
            do jj_est = 1, mpc_size_est - 1

                mpc_nodes(jj_est+1) = &
                    fesim%randbedingungen%mpcs(ii_est)%independend(jj_est)%nid

            end do

            ! Count the full MPC coupling block
            call count_block(mpc_nodes(1:mpc_size_est))

        end if

    end do

    deallocate(mpc_nodes)

end subroutine sol3_estimate_c_nnz


! =================================================================================================
! Count a dense block of matrix entries.
!
! ids contains 1-based global node IDs.
!
! Only rows owned by this rank are counted. Columns are classified as
! diagonal or off-diagonal according to the PETSc ownership range.
!
! =================================================================================================
subroutine count_block(ids)

    implicit none

    integer, intent(in) :: ids(:)

    integer             :: ii_count, jj_count
    PetscInt            :: row_id, col_id, local_row

    do ii_count = 1, size(ids)

        ! Convert row index to PETSc's zero-based indexing
        row_id = ids(ii_count) - 1

        ! Only count rows owned by this rank
        if (row_id < first_local .or. row_id >= last_local) cycle

        local_row = row_id - first_local + 1

        do jj_count = 1, size(ids)

            ! Convert column index to PETSc's zero-based indexing
            col_id = ids(jj_count) - 1

            if (col_id >= first_local .and. col_id < last_local) then

                ! Diagonal block: locally owned columns
                if (d_nnz(local_row) < nlocal) then
                    d_nnz(local_row) = d_nnz(local_row) + 1
                end if

            else

                ! Off-diagonal block: remotely owned columns
                if (o_nnz(local_row) < nremote) then
                    o_nnz(local_row) = o_nnz(local_row) + 1
                end if

            end if

        end do

    end do

end subroutine count_block


end subroutine
