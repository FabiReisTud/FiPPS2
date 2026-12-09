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
!> subroutine for creating the global thermal flux vector q
!
!> @details
!> subroutine for creating the global thermal flux vector q
!
!> @author Fabian Reisener, TU Dresden, WM 2026
!
! =================================================================================================
subroutine sol3_get_q_vec(fesim,C,q,qf,qc,is_free,is_bc)
!=================================================================================================
use fesimulation_typen
#include "petsc/finclude/petscvec.h"
use petscvec
#include "petsc/finclude/petscmat.h"
use petscmat
#include "petsc/finclude/petscis.h"
use petscis

use globale_variablen
use konstanten
use integration_schemes

implicit none

! Inout
Mat,intent(inout)               :: C
! Input
type(fe_simulation), intent(in) :: fesim
IS                              :: is_free,is_bc
! Output
Vec, intent(out)                :: q,qf,qc
! Internal
PetscErrorCode                  :: ierr
PetscMPIInt                     :: rank
integer                         :: ii,jj,kk,ip,np, node_id
integer                         :: nsize
double precision                :: q_flux,q_local(8)
double precision, allocatable   :: q_array(:)
double precision                :: T_ip, T_nodes(8)
integer, allocatable            :: q_indices(:)
integer, dimension(8)           :: node_ids
PetscInt                        :: is_bc_size, is_free_size
Vec                             :: qf_view, qc_view ! intermediary vectors for copying from q
! Internal - Numerical Integration
double precision                :: w_ip,xi_ip(4),eta_ip(4),w_xi(4),w_eta(4)
double precision                :: Ni(8),dNidxi(8),dNideta(8),detJ
double precision                :: node_coords(8,3)
double precision                :: h_conv, T_amb
double precision                :: H_local(8,8)

! Internal - writing
logical                         :: writee = .FALSE.
character(10)                   :: fname ! Q_001.txt - Q_999.txt
PetscViewer                     :: viewer

interface
    subroutine quad8_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta,d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
        double precision, intent(in) :: xi, eta
        double precision, dimension(8), optional, intent(out) :: Ni
        double precision, dimension(8), optional, intent(out) :: dNidxi, dNideta
        double precision, dimension(8), optional, intent(out) :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
    end subroutine quad8_ansatzfunction_xieta
end interface
! =================================================================================================
!
! Initialization
!
call MPI_Comm_rank(PETSC_COMM_WORLD, rank, ierr); CHKERRQ(ierr)

! Allocate q vector with size = number of thermal DOFs (number of nodes for temperature)
nsize = fesim%num_nodes
call VecCreate(PETSC_COMM_WORLD, q, ierr); CHKERRQ(ierr)
call VecSetSizes(q, PETSC_DECIDE, nsize, ierr); CHKERRQ(ierr)
call VecSetFromOptions(q, ierr); CHKERRQ(ierr)
call VecSet(q, 0.0d0, ierr); CHKERRQ(ierr)

if (rank==0) then

  ! Allocate temporary arrays for setting values
  allocate(q_array(nsize))
  allocate(q_indices(nsize))

  ! Initialize arrays
  q_array = 0.0d0
  do ii = 1, nsize
    q_indices(ii) = ii - 1  ! PETSc zero-based indexing
  end do

  ! =================================================================================================
  !
  ! Assemble flux BC contributions
  !
  if (fesim%is_thermal_flux) then
    do ii = 1, size(fesim%thermal%fluxes)
      q_flux      = -fesim%thermal%fluxes(ii)%q
      node_ids(1) = fesim%thermal%fluxes(ii)%nid1
      node_ids(2) = fesim%thermal%fluxes(ii)%nid2
      node_ids(3) = fesim%thermal%fluxes(ii)%nid3
      node_ids(4) = fesim%thermal%fluxes(ii)%nid4
      node_ids(5) = fesim%thermal%fluxes(ii)%nid5
      node_ids(6) = fesim%thermal%fluxes(ii)%nid6
      node_ids(7) = fesim%thermal%fluxes(ii)%nid7
      node_ids(8) = fesim%thermal%fluxes(ii)%nid8

      !!! Compute local flux contributions
      q_local = 0.d0 ! Init the local q-contribution-vector
      ! Get coordinates of the eight surface nodes
      do jj = 1, 8
        node_coords(jj,:) = fesim%knoten%nodes(node_ids(jj))%coords
      end do

      call integration_points_2d( 2, "Gauss",   xi_ip, w_xi, 2, "Gauss",  eta_ip, w_eta)
      do ip=1,4   ! Iter through Integration Points
        w_ip = w_xi(ip)*w_eta(ip)
        call quad8_ansatzfunction_xieta(xi_ip(ip), eta_ip(ip), Ni, dNidxi,dNideta)
        detJ = j_s(xi_ip(ip),eta_ip(ip),node_coords) ! area scaling factor
        q_local = q_local + q_flux * Ni * detJ * w_ip
      end do

      do jj = 1, 8
        q_array(node_ids(jj)) = q_array(node_ids(jj)) + q_local(jj)
      end do
    end do
  end if
  ! =================================================================================================
  !
  ! Assemble convection BC contributions
  !
  if (fesim%is_thermal_convection) then
    write(*,*) 'fesim%is_thermal_convection=',fesim%is_thermal_convection
    do ii = 1, size(fesim%thermal%convections)
      node_ids(1) = fesim%thermal%convections(ii)%nid1
      node_ids(2) = fesim%thermal%convections(ii)%nid2
      node_ids(3) = fesim%thermal%convections(ii)%nid3
      node_ids(4) = fesim%thermal%convections(ii)%nid4
      node_ids(5) = fesim%thermal%convections(ii)%nid5
      node_ids(6) = fesim%thermal%convections(ii)%nid6
      node_ids(7) = fesim%thermal%convections(ii)%nid7
      node_ids(8) = fesim%thermal%convections(ii)%nid8

      !!! Compute local flux contributions
      h_conv  = fesim%thermal%convections(ii)%h
      T_amb   = fesim%thermal%convections(ii)%T_amb
      q_local = 0.d0 ! Init the local q-contribution-vector
      H_local = 0.d0 ! Init the local H-contribution-vector, which will be later added to the C-Matrix
      T_nodes = fesim%thermal%tref ! Init the node-temperature-vector
      ! Get coordinates of the eight surface nodes, get their temperature
      do jj = 1, 8
        node_coords(jj,:) = fesim%knoten%nodes(node_ids(jj))%coords
        if (fesim%thermal%iteration .GT. 1) then
          T_nodes(jj) = fesim%thermal%temperature(node_ids(jj))
        end if
      end do

      call integration_points_2d( 2, "Gauss",   xi_ip, w_xi, 2, "Gauss",  eta_ip, w_eta)
      do ip=1,4   ! Integrate by iterating through all Integration Points
        w_ip = w_xi(ip)*w_eta(ip)
        call quad8_ansatzfunction_xieta(xi_ip(ip), eta_ip(ip), Ni, dNidxi,dNideta)
        detJ = j_s(xi_ip(ip),eta_ip(ip),node_coords) ! determinante of Jacobi Matrix

        ! RHS-contribution of Convective Boundary Condition
        q_flux = h_conv * T_amb ! T_ip > T_amb -> q_flux<0 -> heat is added to the element
        q_local = q_local + Ni * q_flux * detJ * w_ip ! Add IP-contribution to local q-Vector on the RHS

        ! Assemble LHS-contribution of Convective Boundary Condition
        do jj=1,8
          do kk=1,8
            H_local(jj,kk) = H_local(jj,kk) + h_conv*Ni(jj)*Ni(kk)*detJ*w_ip
          end do
        end do
      end do
      ! Add to Array for RHS-Vector
      do jj = 1, 8
        q_array(node_ids(jj)) = q_array(node_ids(jj)) + q_local(jj)
      end do

      ! Add LHS-contribution to C-Matrix directly
      call MatSetValues(C,8,node_ids-1,8,node_ids-1,H_local,ADD_VALUES,ierr); CHKERRQ(ierr)
    end do
  end if

  ! =================================================================================================
  ! Transport the q_array into PETSc vector q at q_indices
  call VecSetValues(q, nsize, q_indices, q_array, INSERT_VALUES, ierr); CHKERRQ(ierr)
  ! Deallocate temporaries
  deallocate(q_array)
  deallocate(q_indices)
end if
! Assemble q-vector
call VecAssemblyBegin(q, ierr); CHKERRQ(ierr)
call VecAssemblyEnd(q, ierr); CHKERRQ(ierr)
if (writee) then
    write(fname, '(A,I0,A)') 'Q_',fesim%thermal%iteration,'.txt'
    call PetscViewerASCIIOpen(PETSC_COMM_SELF, fname, viewer, ierr)
    call VecView(q, viewer, ierr)
    call PetscViewerDestroy(viewer, ierr)
end if
! Get qf
call VecGetSubVector(q,is_free,qf_view,ierr); CHKERRQ(ierr)
call VecDuplicate(qf_view,qf,ierr); CHKERRQ(ierr)
call VecCopy(qf_view,qf,ierr); CHKERRQ(ierr)
call VecRestoreSubVector(q,is_free,qf_view,ierr); CHKERRQ(ierr)
call VecDestroy(qf_view,ierr); CHKERRQ(ierr)
! Get qc
call VecGetSubVector(q,is_bc,qc_view,ierr); CHKERRQ(ierr)
call VecDuplicate(qc_view,qc,ierr); CHKERRQ(ierr)
call VecCopy(qc_view,qc,ierr); CHKERRQ(ierr)
call VecRestoreSubVector(q,is_bc,qc_view,ierr); CHKERRQ(ierr)
call VecDestroy(qc_view,ierr); CHKERRQ(ierr)

! C-Mat-Assembly
call MatAssemblyBegin(C, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)
call MatAssemblyEnd(C, MAT_FINAL_ASSEMBLY, ierr); CHKERRQ(ierr)

return

contains

function j_s(xi, eta, coords) result(detJ)
    implicit none

    double precision, intent(in) :: xi, eta
    double precision, intent(in) :: coords(8,3)
    double precision :: detJ

    double precision :: Ni(8)
    double precision :: dNidxi(8), dNideta(8)
    double precision :: e1(3), e2(3)
    double precision :: cross(3)

    call quad8_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta)

    ! Tangent vectors of the surface, eq. (3.5.5) in Reddy, p.97
    e1 = matmul(dNidxi,  coords)
    e2 = matmul(dNideta, coords)

    ! Cross product
    cross(1) = e1(2)*e2(3) - e1(3)*e2(2)
    cross(2) = e1(3)*e2(1) - e1(1)*e2(3)
    cross(3) = e1(1)*e2(2) - e1(2)*e2(1)

    ! Surface Jacobian determinant (area scaling factor), eq. (3.5.3) in Reddy, p.97
    detJ = sqrt(sum(cross**2))
end function j_s


end subroutine sol3_get_q_vec
