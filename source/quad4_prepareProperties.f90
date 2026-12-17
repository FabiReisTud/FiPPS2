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
!> Preparation of the 4-node shell element properties
!
! =================================================================================================
subroutine quad4_prepareProperties(fesim)
! =================================================================================================
!
! Use
  use konstanten
  use fesimulation_typen
!
! =================================================================================================
!
! Data types
  implicit none

  type(fe_simulation) :: fesim

  integer :: elem
  integer :: ii, kk, ll
  integer :: propid, propm1
  integer :: int_pid, propType
  integer :: err_code = 0
  double precision, dimension(4,3) :: node_coords
!
! =================================================================================================
!
! Initialisation
!
  propm1   = 0
  propType = 0
  int_pid  = 0
!
! =================================================================================================
!
! Calculation
!
    do ii = 1,size(fesim%eigenschaften%pcomps,1)
      if (.not. allocated(fesim%eigenschaften%pcomps(ii)%C)) then
        allocate(fesim%eigenschaften%pcomps(ii)%C(6,6,fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%T(6,6,fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%TInv(6,6,fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%lth(fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%ath(6,fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%nop(fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%angle(fesim%eigenschaften%pcomps(ii)%lay))
        allocate(fesim%eigenschaften%pcomps(ii)%intMatID(fesim%eigenschaften%pcomps(ii)%lay))
      end if
    end do


  do elem=1,size(fesim%elemente%quad4s,1)
    propid = fesim%elemente%quad4s(elem)%pid

    if (propid /= propm1) then
      propType = 0
      int_pid  = 0

      if (fesim%is_pshell == .true.) then
        do kk=1,size(fesim%eigenschaften%pshells,1)
          if (propid == fesim%eigenschaften%pshells(kk)%pid) then
            propType = 1
            int_pid  = kk

            if (allocated(fesim%materialien%mat1s)) then
              do ll=1,size(fesim%materialien%mat1s,1)
                if (fesim%eigenschaften%pshells(kk)%mid1 == fesim%materialien%mat1s(ll)%mid) then
                  fesim%eigenschaften%pshells(kk)%intMat1ID = ll
                  fesim%eigenschaften%pshells(kk)%areaWeight = fesim%eigenschaften%pshells(kk)%mt*fesim%materialien%mat1s(ll)%rho
                  call mat1_calc_missing_value(fesim,ll,fesim%materialien%mat1s(ll)%ym,fesim%materialien%mat1s(ll)%sm,fesim%materialien%mat1s(ll)%nu)
                  exit
                end if
              end do
            end if

            fesim%eigenschaften%pshells(kk)%weight = 0.d0
          end if
        end do
      end if

      if (fesim%is_pcomp == .true.) then
        do kk=1,size(fesim%eigenschaften%pcomps,1)
          if (propid == fesim%eigenschaften%pcomps(kk)%pid) then
            if (propType .NE. 0) then
              write(*,*) 'More than one property found for Quad4 element ', fesim%elemente%quad4s(elem)%eid
              err_code = 1
              goto 9999
            end if

            propType = 2
            int_pid  = kk

            call mat8(fesim,kk,fesim%eigenschaften%pcomps(kk)%lay,fesim%eigenschaften%pcomps(kk)%C,fesim%eigenschaften%pcomps(kk)%T,fesim%eigenschaften%pcomps(kk)%TInv,fesim%eigenschaften%pcomps(kk)%lth,fesim%eigenschaften%pcomps(kk)%ath,fesim%eigenschaften%pcomps(kk)%nop,fesim%eigenschaften%pcomps(kk)%angle,fesim%eigenschaften%pcomps(kk)%tth,fesim%eigenschaften%pcomps(kk)%penaltyStiffness,fesim%eigenschaften%pcomps(kk)%intMatID,fesim%eigenschaften%pcomps(kk)%areaWeight)

            fesim%eigenschaften%pcomps(kk)%weight = 0.d0
          end if
        end do
      end if

      if (propType .EQ. 0) then
        write(*,*) 'No Property found for Quad4 element ', fesim%elemente%quad4s(elem)%eid
        err_code = 2
        goto 9999
      end if

      propm1 = propid
    end if

    fesim%elemente%quad4s(elem)%propType = propType
    fesim%elemente%quad4s(elem)%int_pid  = int_pid

    do kk = 1,4
      node_coords(kk,1:3) = fesim%knoten%nodes(fesim%elemente%quad4s(elem)%nids(kk))%coords(1:3)
    end do

    call quad4_area(node_coords,fesim%elemente%quad4s(elem)%area)
  end do

9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_prepareProperties'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

end subroutine quad4_prepareProperties
