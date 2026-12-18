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
use integration_schemes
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
  subroutine sol3_tsolid20_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,zeta_ip,w_xi,w_eta,w_zeta,Ni,lsolid20Num,elemNum,k,c_elem)
    use integration_schemes
    use fesimulation_typen
    implicit none
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(20,3)
    integer, intent(in)                  :: node_ids(20),N
    double precision, intent(in)         :: xi_ip(:),eta_ip(:),zeta_ip(:),w_xi(:),w_eta(:),w_zeta(:)
    double precision, intent(in)         :: Ni(:,:)
    integer, intent(in)                  :: lsolid20Num, elemNum
    type(thermal_curve_type), intent(in) :: k
    double precision, intent(out)        :: c_elem(20,20)
  end subroutine sol3_tsolid20_cond

  subroutine sol3_tshell8_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,w_xi,w_eta,Ni,tshell8Num,elemNum,k,thickness,tshell8_C)
    use integration_schemes
    use fesimulation_typen
    implicit none
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(8,3), thickness
    integer, intent(in)                  :: node_ids(8),N
    double precision, intent(in)         :: xi_ip(:),eta_ip(:),w_xi(:),w_eta(:)
    double precision, intent(in)         :: Ni(:,:)
    integer, intent(in)                  :: tshell8Num, elemNum
    type(thermal_curve_type), intent(in) :: k
    double precision, intent(out), dimension(8,8)   :: tshell8_C
  end subroutine sol3_tshell8_cond

  subroutine sol3_tbeam2_cond(fesim,node_coords,node_ids,N,xi_ip,w_xi,beam2Num,elemNum,k,c_elem)
    ! Use
    use integration_schemes
    use fesimulation_typen
    ! Input
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(2,3)  !< nodal coordinates of element nodes
    integer, intent(in)                  :: node_ids(2)       !< node-ids
    integer, intent(in)                  :: N
    double precision, intent(in)         :: xi_ip(:),w_xi(:)
    integer, intent(in)                  :: beam2Num           !< index of the beam2 element in fesim%elemente%beam2s
    integer, intent(in)                  :: elemNum           !< element number (eid)
    type(thermal_curve_type), intent(in) :: k                  !< thermal curve of element
    ! Output
    double precision, intent(out), dimension(2,2) :: c_elem !< 2x2-Element conduction matrix
  end subroutine

  subroutine sol3_tlsolid8_cond(fesim,node_coords,node_ids,int_pid,lsolid8Num,elemNum,k,c_elem)
    use integration_schemes
    use fesimulation_typen
    implicit none
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(8,3)
    integer, intent(in)                  :: node_ids(8)
    integer, intent(in)                  :: int_pid
    integer, intent(in)                  :: lsolid8Num, elemNum
    type(thermal_curve_type), intent(in) :: k
    double precision, intent(out)        :: c_elem(8,8)
  end subroutine sol3_tlsolid8_cond

  subroutine sol3_tquad4_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,w_xi,w_eta,Ni,tquad4Num,elemNum,k,thickness,tquad4_C)
    use integration_schemes
    use fesimulation_typen
    implicit none
    type(fe_simulation), intent(in)      :: fesim
    double precision, intent(in)         :: node_coords(4,3), thickness
    integer, intent(in)                  :: node_ids(4),N
    double precision, intent(in)         :: xi_ip(:),eta_ip(:),w_xi(:),w_eta(:)
    double precision, intent(in)         :: Ni(:,:)
    integer, intent(in)                  :: tquad4Num, elemNum
    type(thermal_curve_type), intent(in) :: k
    double precision, intent(out), dimension(4,4) :: tquad4_C
  end subroutine sol3_tquad4_cond

  subroutine quad4_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      double precision, intent(in)                              :: xi, eta
      double precision, dimension(4), optional, intent(out)     :: Ni
      double precision, dimension(4), optional, intent(out)     :: dNidxi, dNideta
      double precision, dimension(4), optional, intent(out)     :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
  end subroutine quad4_ansatzfunction_xieta

  subroutine hexa20_shapefunctions_xi_eta_zeta(xi,eta,zeta,Ni,dNidxi,dNideta,dNidzeta)
    !use
    use globale_variablen
    implicit none
    !in
    double precision, intent(in)::xi,eta,zeta
    !out
    double precision, optional ,intent(out),dimension(20)::Ni,dNidxi,dNideta,dNidzeta
  end subroutine

  subroutine quad8_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      ! Input
      double precision, intent(in)                              :: xi, eta
      ! Output
      double precision, dimension(8), optional, intent(out)     :: Ni
      double precision, dimension(8), optional, intent(out)     :: dNidxi, dNideta
      double precision, dimension(8), optional, intent(out)     :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
    end subroutine quad8_ansatzfunction_xieta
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
Mat,intent(inout)                 :: C !< C
!
! Input + Output
!
!
! Internal
!
integer, allocatable                :: node_ids (:)
double precision, allocatable       :: node_coords (:,:)
double precision, allocatable       :: c_elem (:,:)
Mat                                 :: preall ! preallocator for C

integer                             :: ii,jj, kk,ll,e,lsolid20Num,quad8Num,beam2Num,lsolid8Num,quad4Num,elemNum=0
PetscInt                            :: nlocal,nnodes_global,mpc_size
integer                             :: err_code=0
integer                             :: pid, tmidid
type(thermal_curve_type)            :: k
double precision                    :: t

!MPC
PetscReal                           :: mpc_pen,self_mpc_pen
PetscInt                            :: max_mpc_size
PetscInt,allocatable                :: a_indices(:)
PetscReal,allocatable               :: a_vals(:),arr_penalty(:,:)
logical,allocatable                 :: s_id_seen(:) ! keeps track of whether an s_id has already been added. this is necessary, since each mech. dof requires its own mpc

double precision                    :: mat_info(MAT_INFO_SIZE)
double precision                    :: t0,t1

logical                             :: t_found, k_found, prop_found
double precision,allocatable        :: xi_ip(:),eta_ip(:),zeta_ip(:),w_xi(:),w_eta(:),w_zeta(:),Ni(:,:)
integer                             :: N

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
! Create the C-Matrix. This and the destroy are only run once to save time on repetitive (de)allocation
if (fesim%thermal%iteration==1) then
  ! == ndof
  nnodes_global = size(fesim%knoten%nodes)
  ! Allocate preallocation arrays for LOCAL rows only
  nlocal = count(mpi_node_proc_dist == rank) ! number of local nodes is set according to the mpi_node_proc_map
  ! Create preallocator
  call write_preallocator(fesim,preall)
  ! Create global conductivity matrix C
  call MatCreate(PETSC_COMM_WORLD,C,ierr); CHKERRQ(ierr)
  call MatSetType(C,MATMPIAIJ,ierr); CHKERRQ(ierr)
  call MatSetSizes(C,nlocal,nlocal,nnodes_global,nnodes_global,ierr); CHKERRQ(ierr)
  call MatPreallocatorPreallocate(preall, PETSC_TRUE, C, ierr); CHKERRQ(ierr)
  call MatDestroy(preall,ierr); CHKERRQ(ierr)
  call MatSetOption(C, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE, ierr); CHKERRQ(ierr)  ! Throw an error, if a MalAllocation occurs (shouldnt happen)
  call MatSetOption(C, MAT_NO_OFF_PROC_ENTRIES, PETSC_FALSE, ierr); CHKERRQ(ierr)          ! Throw an error if values are inserted into C at another rank
else
  call MatZeroEntries(C,ierr); CHKERRQ(ierr)
end if
! Iter through all the elements
! Solid20s
if (fesim%is_lsolid20) then
  allocate(node_ids(20),node_coords(20,3),c_elem(20,20))
  ! Get integration points
  N = 8
  allocate(xi_ip(N),eta_ip(N),zeta_ip(N),w_xi(N),w_eta(N),w_zeta(N))
  call integration_points_3d( 2, "Gauss",   xi_ip, w_xi, &
                            2, "Gauss",  eta_ip, w_eta, &
                            2, "Gauss", zeta_ip, w_zeta)
  ! Get shape function for each Node at each integration point
  allocate(Ni(N,20))
  do jj=1,N
    call hexa20_shapefunctions_xi_eta_zeta(xi_ip(jj), eta_ip(jj), zeta_ip(jj), Ni(jj,:))
  end do
  ! Iter over lsolid20s
  do jj = 1,size(fesim%elemente%lsolid20s,1)
    if (mpi_lsolid20_proc_dist(jj) .NE. rank) cycle
    lsolid20Num = fesim%elemente%lsolid20s(jj)%eid
    pid = fesim%elemente%lsolid20s(jj)%pid ! PropertyID des Elements
    ! Check that a solid property with this PID exists
    prop_found = .false.
    if (allocated(fesim%eigenschaften%plsolids)) then
      do ii=1,size(fesim%eigenschaften%plsolids)
        if (fesim%eigenschaften%plsolids(ii)%pid == pid) then
          prop_found = .true.
          exit
        end if
      end do
    end if
    if (.not. prop_found) then
       write(*,*) 'for lsolid20 number:               ', lsolid20Num
       write(*,*) 'could not find solid property with PID:', pid
       err_code = 2
       goto 9999
    end if
    tmidid = 0
    prop_found= .false.
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        prop_found = .true.
        exit
      end if
    end do
    if (.not. prop_found) then
       write(*,*) 'for lsolid20 number:               ', lsolid20Num
       write(*,*) 'could not find thermal property number:    ',pid
       err_code = 2
       goto 9999
    end if
    if (tmidid == 0) then
       write(*,*) 'for lsolid20 number:               ',lsolid20Num
       write(*,*) 'with thermal property number:      ',pid
       write(*,*) 'no tmid defined, tmidid:           ',tmidid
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
      write(*,*) 'for lsolid20 number:                  ',lsolid20Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find tmid with tmidid:      ',tmidid
      err_code = 2
      goto 9999
    end if

    ! Get node_ids and node_coords
    do ii=1,20
        node_ids(ii) = fesim%elemente%lsolid20s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do

    ! Get local tsolid20_C-Matrix
    call sol3_tsolid20_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,zeta_ip,w_xi,w_eta,w_zeta,Ni,lsolid20Num,elemNum,k,c_elem)

    ! Get penalty
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))

    ! Set values in petsc matrix
    call MatSetValues(C,20,node_ids-1,20,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
  end do
  deallocate(node_ids,node_coords,c_elem)
  deallocate(xi_ip,eta_ip,zeta_ip,w_xi,w_eta,w_zeta,Ni)
end if
! Lsolid8s
if (fesim%is_lsolid8) then
  allocate(node_ids(8),node_coords(8,3),c_elem(8,8))
  N = 4
  allocate(xi_ip(N),eta_ip(N),w_xi(N),w_eta(N))
  call integration_points_2d( 2, "Gauss",   xi_ip, w_xi, &
                              2, "Gauss",  eta_ip, w_eta)
  do jj = 1,size(fesim%elemente%lsolid8s,1)
    if (mpi_lsolid8_proc_dist(jj) .NE. rank) cycle
    lsolid8Num = fesim%elemente%lsolid8s(jj)%eid
    pid = fesim%elemente%lsolid8s(jj)%pid
    ! Check that a solid property with this PID exists
    prop_found = .false.
    if (allocated(fesim%eigenschaften%plsolids)) then
      do ii=1,size(fesim%eigenschaften%plsolids)
        if (fesim%eigenschaften%plsolids(ii)%pid == pid) then
          prop_found = .true.
          exit
        end if
      end do
    end if
    if (.not. prop_found) then
       write(*,*) 'for lsolid8 number:                    ', lsolid8Num
       write(*,*) 'could not find solid property with PID:', pid
       err_code = 2
       goto 9999
    end if
    tmidid = 0
    prop_found= .false.
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        prop_found = .true.
        exit
      end if
    end do
    if (.not. prop_found) then
       write(*,*) 'for lsolid8 number:                      ', lsolid8Num
       write(*,*) 'could not find thermal property number:  ',pid
       err_code = 2
       goto 9999
    end if
    if (tmidid == 0) then
       write(*,*) 'for lsolid8 number:                ',lsolid8Num
       write(*,*) 'with thermal property number:      ',pid
       write(*,*) 'no tmid defined, tmidid:           ',tmidid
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
       write(*,*) 'for lsolid8 number:                  ', lsolid8Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find tmid with tmidid:      ',tmidid
      err_code = 2
      goto 9999
    end if

    do ii=1,8
        node_ids(ii) = fesim%elemente%lsolid8s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do
    call sol3_tlsolid8_cond(fesim,node_coords,node_ids,fesim%elemente%lsolid8s(jj)%int_pid,lsolid8Num,elemNum,k,c_elem)
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))
    call MatSetValues(C,8,node_ids-1,8,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
  end do
  deallocate(node_ids,node_coords,c_elem)
  deallocate(xi_ip,eta_ip,w_xi,w_eta)
end if
! QUAD4s
if (fesim%is_quad4) then
  allocate(node_ids(4),node_coords(4,3),c_elem(4,4))
  N = 4
  allocate(xi_ip(N),eta_ip(N),w_xi(N),w_eta(N))
  call integration_points_2d( 2, "Gauss",   xi_ip, w_xi, &
                              2, "Gauss",  eta_ip, w_eta)
  allocate(Ni(N,4))
  do jj=1,N
    call quad4_ansatzfunction_xieta(xi_ip(jj), eta_ip(jj), Ni(jj,:))
  end do
  do jj = 1,size(fesim%elemente%quad4s,1)
    if (mpi_quad4_proc_dist(jj) .NE. rank) cycle
    quad4Num = fesim%elemente%quad4s(jj)%eid
    pid = fesim%elemente%quad4s(jj)%pid

    ! Determine the thickness and check that the shell property is supported
    t = 0.d0
    prop_found = .false.
    if (allocated(fesim%eigenschaften%pshells)) then
      do ii=1,size(fesim%eigenschaften%pshells)
        if (fesim%eigenschaften%pshells(ii)%pid==pid) then
          t = fesim%eigenschaften%pshells(ii)%mt
          prop_found = .true.
          exit
        end if
      end do
    end if
    if (.not. prop_found .and. allocated(fesim%eigenschaften%pcomps)) then
      do ii=1,size(fesim%eigenschaften%pcomps)
        if (fesim%eigenschaften%pcomps(ii)%pid==pid) then
          write(*,*) 'for quad4 number:                  ', quad4Num
          write(*,*) 'with property number:              ',pid
          write(*,*) 'thermal calculation for pcomp properties is not implemented yet'
          err_code = 2
          goto 9999
        end if
      end do
    end if
    if (.not. prop_found) then
       write(*,*) 'for quad4 number:                  ', quad4Num
       write(*,*) 'with property number:              ',pid
       write(*,*) 'could not find shell property with PID'
       err_code = 2
       goto 9999
    end if

    tmidid = 0
    prop_found = .false.
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        prop_found = .true.
        exit
      end if
    end do
    if (.not. prop_found) then
       write(*,*) 'for quad4 number:                        ',quad4Num
       write(*,*) 'could not find thermal property number:  ',pid
       err_code = 2
       goto 9999
    end if
    if (tmidid == 0) then
       write(*,*) 'for quad4 number:              ',quad4Num
       write(*,*) 'with thermal property number:  ',pid
       write(*,*) 'no tmid defined, tmidid:       ',tmidid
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
      write(*,*) 'for quad4 number:                     ', quad4Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find any thermal mat w nr.: ',tmidid
      err_code = 2
      goto 9999
    end if

    do ii=1,4
        node_ids(ii) = fesim%elemente%quad4s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do

    call sol3_tquad4_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,w_xi,w_eta,Ni,quad4Num,elemNum,k,t,c_elem)
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))
    call MatSetValues(C,4,node_ids-1,4,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
  end do
  deallocate(node_ids,node_coords,c_elem)
  deallocate(xi_ip,eta_ip,w_xi,w_eta,Ni)
end if
! QUAD8s
if (fesim%is_quad8) then
  allocate(node_ids(8),node_coords(8,3),c_elem(8,8))
  ! Get integration points
  N = 4
  allocate(xi_ip(N),eta_ip(N),w_xi(N),w_eta(N))
  call integration_points_2d( 2, "Gauss",   xi_ip, w_xi, &
                              2, "Gauss",  eta_ip, w_eta)
  ! Get shape function for each Node at each integration point
  allocate(Ni(N,8))
  do jj=1,N
    call quad8_ansatzfunction_xieta(xi_ip(jj), eta_ip(jj), Ni(jj,:))
  end do
  do jj = 1,size(fesim%elemente%quad8s,1)
    if (mpi_quad8_proc_dist(jj) .NE. rank) cycle
    quad8Num = fesim%elemente%quad8s(jj)%eid
    pid = fesim%elemente%quad8s(jj)%pid ! PropertyID des Elements

    ! Determine the thickness and check that the shell property is supported
    t = 0.d0
    prop_found = .false.
    if (allocated(fesim%eigenschaften%pshells)) then
      do ii=1,size(fesim%eigenschaften%pshells)
        if (fesim%eigenschaften%pshells(ii)%pid==pid) then
          t = fesim%eigenschaften%pshells(ii)%mt
          prop_found = .true.
          exit
        end if
      end do
    end if
    if (.not. prop_found .and. allocated(fesim%eigenschaften%pcomps)) then
      do ii=1,size(fesim%eigenschaften%pcomps)
        if (fesim%eigenschaften%pcomps(ii)%pid==pid) then
          write(*,*) 'for quad8 number:                  ', quad8Num
          write(*,*) 'with property number:              ',pid
          write(*,*) 'thermal calculation for pcomp properties is not implemented yet'
          err_code = 2
          goto 9999
        end if
      end do
    end if
    if (.not. prop_found) then
       write(*,*) 'for quad4 number:                  ', quad8Num
       write(*,*) 'with property number:              ',pid
       write(*,*) 'could not find shell property with PID'
       err_code = 2
       goto 9999
    end if

    tmidid = 0
    prop_found = .false.
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        prop_found = .true.
        exit
      end if
    end do
    if (.not. prop_found) then
       write(*,*) 'for quad8 number:                        ',quad8Num
       write(*,*) 'could not find thermal property number:  ',pid
       err_code = 2
       goto 9999
    end if
    if (tmidid == 0) then
       write(*,*) 'for quad8 number:              ',quad8Num
       write(*,*) 'with thermal property number:  ',pid
       write(*,*) 'no tmid defined, tmidid:       ',tmidid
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
      write(*,*) 'for quad8 number:                     ',quad8Num
      write(*,*) 'property number:                      ',pid
      write(*,*) 'could not find any thermal mat w nr.: ',tmidid
      err_code = 2
      goto 9999
    end if

    ! Get node_ids and node_coords
    do ii=1,8
        node_ids(ii) = fesim%elemente%quad8s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do

    ! Get local tshell8_C-Matrix
    call sol3_tshell8_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,w_xi,w_eta,Ni,quad8Num,elemNum,k,t,c_elem)

    ! Get penalty! Get penalty
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))

    ! Set values in petsc matrix
    call MatSetValues(C,8,node_ids-1,8,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
  end do
  deallocate(node_ids,node_coords,c_elem)
  deallocate(xi_ip,eta_ip,w_xi,w_eta)
end if
! BEAM2s
if (fesim%is_beam2) then
  allocate(node_ids(2),node_coords(2,3),c_elem(2,2))
  N = 2
  allocate(xi_ip(N),w_xi(N))
  ! Get Gauss points and weights for 2-point 1d-integration
  ! call gauss_integration(2, xi, w_xi) ! <--cant use this, because it goes from xi=[-1,1], but legacy beam2_shape_function-routine needs xi=[0,1]
  ! Therefore, compute xi and w_xi manually:
  xi_ip(1) = 0.5 + 1/sqrt(12.0)
  xi_ip(2) = 0.5 - 1/sqrt(12.0)
  w_xi = 1.0d0
  do jj=1,size(fesim%elemente%beam2s,1)
    if (mpi_beam2_proc_dist(jj) .NE. rank) cycle
    beam2Num = fesim%elemente%beam2s(jj)%eid
    pid = fesim%elemente%beam2s(jj)%pid ! PropertyID des Elements
    ! Check that a beam property with this PID exists
    prop_found = .false.
    if (allocated(fesim%eigenschaften%pbeams)) then
      do ii=1,size(fesim%eigenschaften%pbeams)
        if (fesim%eigenschaften%pbeams(ii)%pid == pid) then
          prop_found = .true.
          exit
        end if
      end do
    end if
    if (.not. prop_found) then
       write(*,*) 'for beam2 number:                  ', beam2Num
       write(*,*) 'could not find beam property with PID:', pid
       err_code = 2
       goto 9999
    end if
    tmidid = 0
    do ii=1,size(fesim%thermal%propthermals)
      if (fesim%thermal%propthermals(ii)%propid==pid) then
        tmidid = fesim%thermal%propthermals(ii)%tmidid
        exit
      end if
    end do
    if (tmidid .EQ. 0) then
       write(*,*) 'for beam2 number:                        ',beam2Num
       write(*,*) 'could not find thermal property number:  ',pid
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
      write(*,*) 'for beam2 number:                 ', beam2Num
      write(*,*) 'property number:                  ',pid
      write(*,*) 'could not find tmid with tmidid:  ',tmidid
      err_code = 2
      goto 9999
    end if

    ! Get node_ids and node_coords
    do ii=1,2
        node_ids(ii) = fesim%elemente%beam2s(jj)%nids(ii)
        node_coords(ii,:) = fesim%knoten%nodes(node_ids(ii))%coords
    end do
    ! Get local tbeam2_C-Matrix
    call sol3_tbeam2_cond(fesim,node_coords,node_ids,N,xi_ip,w_xi,beam2Num,elemNum,k,c_elem)

    ! Get penalty! Get penalty
    self_mpc_pen = max(self_mpc_pen,maxval(abs(c_elem)))

    ! Set values in petsc matrix
    call MatSetValues(C,2,node_ids-1,2,node_ids-1,c_elem,ADD_VALUES,ierr); CHKERRQ(ierr)
  end do
  deallocate(node_ids,node_coords,c_elem)
  deallocate(xi_ip,w_xi)
end if

! Set the global mpc_pen to the max of self_mpc_pen from all ranks
call MPI_Allreduce(self_mpc_pen, mpc_pen, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PETSC_COMM_WORLD, ierr); CHKERRQ(ierr)

!! Add Penalty-MPC-contributions to the C-Matrix
!! For now, this is only done on rank 0, since the number of mpcs is usually pretty small
if (rank == 0 .and. fesim%is_mpc .and. allocated(fesim%randbedingungen%mpcs)) then
  write(*,*) 'Adding the Penalty-MPC-Contributions to the C-Matrix'
  mpc_pen = mpc_pen * 10000 ! increase max element stiffness by xxx
  allocate(s_id_seen(fesim%num_nodes))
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
  deallocate(a_vals,a_indices,arr_penalty,s_id_seen)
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

! =================================================================================================
!
! Error handling
!
9999 continue

if (err_code /= 0) then

   write(*,*)                      'An error occured in subroutine'
   write(*,*)                      'sol3_get_c_mat'
   write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
   write(*,*)                      'exit program '
   stop

end if

contains

! =================================================================================================
! Write a preallocator for the C matrix with zero-entries
! =================================================================================================
subroutine write_preallocator(fesim,preall)
#include "petsc/finclude/petscmat.h"
  use petscmat

  implicit none

  ! Input
  type(fe_simulation), intent(in) :: fesim
  ! Output
  Mat, intent(out)                :: preall
  ! Internal
  double precision, allocatable   :: zeros(:,:)
  integer, allocatable            :: mpc_indices(:)
  integer                         :: mpc_size

  ! Create preallocator
  call MatCreate(PETSC_COMM_WORLD,preall,ierr); CHKERRQ(ierr)
  call MatSetType(preall, MATPREALLOCATOR, ierr); CHKERRQ(ierr)
  call MatSetSizes(preall, nlocal, nlocal, nnodes_global, nnodes_global, ierr); CHKERRQ(ierr)
  call MatSetUp(preall, ierr); CHKERRQ(ierr)

  ! Iterate through elements
  if (allocated(fesim%elemente%lsolid20s)) then
    allocate(zeros(20,20))
    zeros=0
    do ii=1,size(fesim%elemente%lsolid20s)
      if (mpi_lsolid20_proc_dist(ii) .ne. rank) cycle
      call MatSetValues(preall,20,fesim%elemente%lsolid20s(ii)%nids-1,20,fesim%elemente%lsolid20s(ii)%nids-1,zeros,INSERT_VALUES,ierr); CHKERRQ(ierr)
    end do
    deallocate(zeros)
  end if

  if (allocated(fesim%elemente%lsolid8s)) then
    allocate(zeros(8,8))
    zeros=0
    do ii=1,size(fesim%elemente%lsolid8s)
      if (mpi_lsolid8_proc_dist(ii) .ne. rank) cycle
      call MatSetValues(preall,8,fesim%elemente%lsolid8s(ii)%nids-1,8,fesim%elemente%lsolid8s(ii)%nids-1,zeros,INSERT_VALUES,ierr); CHKERRQ(ierr)
    end do
    deallocate(zeros)
  end if

  if (allocated(fesim%elemente%quad8s)) then
    allocate(zeros(8,8))
    zeros=0
    do ii=1,size(fesim%elemente%quad8s)
      if (mpi_quad8_proc_dist(ii) .ne. rank) cycle
      call MatSetValues(preall,8,fesim%elemente%quad8s(ii)%nids-1,8,fesim%elemente%quad8s(ii)%nids-1,zeros,INSERT_VALUES,ierr); CHKERRQ(ierr)
    end do
    deallocate(zeros)
  end if

  if (allocated(fesim%elemente%quad4s)) then
    allocate(zeros(4,4))
    zeros=0
    do ii=1,size(fesim%elemente%quad4s)
      if (mpi_quad4_proc_dist(ii) .ne. rank) cycle
      call MatSetValues(preall,4,fesim%elemente%quad4s(ii)%nids-1,4,fesim%elemente%quad4s(ii)%nids-1,zeros,INSERT_VALUES,ierr); CHKERRQ(ierr)
    end do
    deallocate(zeros)
  end if

  if (allocated(fesim%elemente%beam2s)) then
    allocate(zeros(2,2))
    zeros=0
    do ii=1,size(fesim%elemente%beam2s)
      if (mpi_beam2_proc_dist(ii) .ne. rank) cycle
      call MatSetValues(preall,2,fesim%elemente%beam2s(ii)%nids-1,2,fesim%elemente%beam2s(ii)%nids-1,zeros,INSERT_VALUES,ierr); CHKERRQ(ierr)
    end do
    deallocate(zeros)
  end if

  if (rank==0 .and. allocated(fesim%randbedingungen%mpcs)) then
    max_mpc_size = 0
    do ii=1,size(fesim%randbedingungen%mpcs)
      max_mpc_size = max(max_mpc_size,size(fesim%randbedingungen%mpcs(ii)%independend)+1)
    end do
    if (max_mpc_size > 0) then
      allocate(mpc_indices(max_mpc_size),zeros(max_mpc_size,max_mpc_size))
      zeros = 0
      do ii=1,size(fesim%randbedingungen%mpcs)
        mpc_size = size(fesim%randbedingungen%mpcs(ii)%independend)+1
        mpc_indices(1) = fesim%randbedingungen%mpcs(ii)%dependend%nid
        do jj=2,mpc_size
          mpc_indices(jj) = fesim%randbedingungen%mpcs(ii)%independend(jj-1)%nid
        end do
        call MatSetValues(preall,mpc_size,mpc_indices(1:mpc_size)-1,mpc_size,mpc_indices(1:mpc_size)-1,zeros(1:mpc_size,1:mpc_size),INSERT_VALUES,ierr); CHKERRQ(ierr)
      end do
      deallocate(mpc_indices,zeros)
    end if
  end if

  ! MatAssembly
  call MatAssemblyBegin(preall, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
  call MatAssemblyEnd(preall, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
end subroutine

end subroutine
