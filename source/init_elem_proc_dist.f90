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
!
!> @details
!
!> @author
!
!> $Id: init_elem_proc_dist.f90 484 2024-10-18 14:28:29Z s1080304 $
!> $Author: s1080304 $
!> $Revision: 484 $
!> $Date: 2024-10-18 16:28:29 +0200 (Fr, 18. Okt 2024) $
!
! =================================================================================================
subroutine init_elem_proc_dist(fesim,mpisize)

  use fesimulation_typen
  use globale_variablen

#include "petsc/finclude/petscsys.h"
  use petscsys

  implicit none

  type(fe_simulation) :: fesim
  PetscMPIInt :: mpisize
  integer     :: ii, elem, offset
  integer     :: node_num,beam2_num,quad8_num,lsolid20_num,lsolid8_num,quad4_num, num, rem
  integer, dimension(mpisize) :: elem_num_p_proc

  if (fesim%is_node .eq. .true.) then
    node_num = size(fesim%knoten%nodes,1)
    allocate(mpi_node_proc_dist(node_num))

    mpi_node_proc_dist = 0

    num = node_num / mpisize

    rem = MOD(node_num,mpisize)

    elem_num_p_proc = num

    do ii = 1, rem

      elem_num_p_proc(ii) = elem_num_p_proc(ii) + 1

    end do

    offset = elem_num_p_proc(1)
    do ii = 2, mpisize
      do elem = offset+1, offset+elem_num_p_proc(ii)
        mpi_node_proc_dist(elem) = ii-1
      end do
      offset = offset + elem_num_p_proc(ii)
    end do
  end if

  if (fesim%is_beam2 .eq. .true.) then

    beam2_num = size(fesim%elemente%beam2s,1)
    allocate(mpi_beam2_proc_dist(beam2_num))

    mpi_beam2_proc_dist = 0

    num = beam2_num / mpisize

    rem = MOD(beam2_num,mpisize)

    elem_num_p_proc = num

    do ii = 1, rem

      elem_num_p_proc(ii) = elem_num_p_proc(ii) + 1

    end do

    offset = elem_num_p_proc(1)
    do ii = 2, mpisize
      do elem = offset+1, offset+elem_num_p_proc(ii)
        mpi_beam2_proc_dist(elem) = ii-1
      end do
      offset = offset + elem_num_p_proc(ii)
    end do

  end if

  if (fesim%is_quad8 .eq. .true.) then

    quad8_num = size(fesim%elemente%quad8s,1)
    allocate(mpi_quad8_proc_dist(quad8_num))

    mpi_quad8_proc_dist = 0

    num = quad8_num / mpisize

    rem = MOD(quad8_num,mpisize)

    elem_num_p_proc = num

    do ii = 1, rem

      elem_num_p_proc(ii) = elem_num_p_proc(ii) + 1

    end do

    offset = elem_num_p_proc(1)
    do ii = 2, mpisize
      do elem = offset+1, offset+elem_num_p_proc(ii)
        mpi_quad8_proc_dist(elem) = ii-1
      end do
      offset = offset + elem_num_p_proc(ii)
    end do

  end if

  if (fesim%is_lsolid20 .eq. .true.) then

    lsolid20_num = size(fesim%elemente%lsolid20s,1)
    if (allocated(mpi_lsolid20_proc_dist) .eq. .true.) deallocate(mpi_lsolid20_proc_dist)
    allocate(mpi_lsolid20_proc_dist(lsolid20_num))

    mpi_lsolid20_proc_dist = 0

    num = lsolid20_num/ mpisize

    rem = MOD(lsolid20_num,mpisize)

    elem_num_p_proc = num

    do ii = 1, rem

      elem_num_p_proc(ii) = elem_num_p_proc(ii) + 1

    end do

    offset = elem_num_p_proc(1)
    do ii = 2, mpisize
      do elem = offset+1, offset+elem_num_p_proc(ii)
        mpi_lsolid20_proc_dist(elem) = ii-1
      end do
      offset = offset + elem_num_p_proc(ii)
    end do

  end if

  if (fesim%is_lsolid8 .eq. .true.) then

    lsolid8_num = size(fesim%elemente%lsolid8s,1)
    if (allocated(mpi_lsolid8_proc_dist) .eq. .true.) deallocate(mpi_lsolid8_proc_dist)
    allocate(mpi_lsolid8_proc_dist(lsolid8_num))

    mpi_lsolid8_proc_dist = 0

    num = lsolid8_num / mpisize
    rem = MOD(lsolid8_num,mpisize)
    elem_num_p_proc = num
    do ii = 1, rem
      elem_num_p_proc(ii) = elem_num_p_proc(ii) + 1
    end do

    offset = elem_num_p_proc(1)
    do ii = 2, mpisize
      do elem = offset+1, offset+elem_num_p_proc(ii)
        mpi_lsolid8_proc_dist(elem) = ii-1
      end do
      offset = offset + elem_num_p_proc(ii)
    end do

  end if

  if (fesim%is_quad4 .eq. .true.) then

    quad4_num = size(fesim%elemente%quad4s,1)
    if (allocated(mpi_quad4_proc_dist) .eq. .true.) deallocate(mpi_quad4_proc_dist)
    allocate(mpi_quad4_proc_dist(quad4_num))

    mpi_quad4_proc_dist = 0

    num = quad4_num / mpisize
    rem = MOD(quad4_num,mpisize)
    elem_num_p_proc = num
    do ii = 1, rem
      elem_num_p_proc(ii) = elem_num_p_proc(ii) + 1
    end do

    offset = elem_num_p_proc(1)
    do ii = 2, mpisize
      do elem = offset+1, offset+elem_num_p_proc(ii)
        mpi_quad4_proc_dist(elem) = ii-1
      end do
      offset = offset + elem_num_p_proc(ii)
    end do

  end if

end subroutine init_elem_proc_dist
