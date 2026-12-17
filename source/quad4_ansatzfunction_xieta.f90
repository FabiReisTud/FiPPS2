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
!> Calculates all necessary values for numerical integration of a 4-node
!> bilinear shell element quad4
!
! =================================================================================================
subroutine quad4_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)

  implicit none
!
! =================================================================================================
!
! Data types
!
  double precision, intent(in)                                  :: xi
  double precision, intent(in)                                  :: eta

  double precision, dimension(4), optional, intent(out)         :: Ni
  double precision, dimension(4), optional, intent(out)         :: dNidxi
  double precision, dimension(4), optional, intent(out)         :: dNideta
  double precision, dimension(4), optional, intent(out)         :: d2Nidxi2
  double precision, dimension(4), optional, intent(out)         :: d2Nidxideta
  double precision, dimension(4), optional, intent(out)         :: d2Nidetadxi
  double precision, dimension(4), optional, intent(out)         :: d2Nideta2

  integer                                                       :: err_code=0
!
! =================================================================================================
!
! Calculation
!
  if (present(Ni) .eq. .true.) then
    Ni(1) = 0.25D0*(1.D0-xi)*(1.D0-eta)
    Ni(2) = 0.25D0*(1.D0+xi)*(1.D0-eta)
    Ni(3) = 0.25D0*(1.D0+xi)*(1.D0+eta)
    Ni(4) = 0.25D0*(1.D0-xi)*(1.D0+eta)
  end if

  if (present(dNidxi) .eq. .true.) then
    dNidxi(1) = -0.25D0*(1.D0-eta)
    dNidxi(2) =  0.25D0*(1.D0-eta)
    dNidxi(3) =  0.25D0*(1.D0+eta)
    dNidxi(4) = -0.25D0*(1.D0+eta)
  end if

  if (present(dNideta) .eq. .true.) then
    dNideta(1) = -0.25D0*(1.D0-xi)
    dNideta(2) = -0.25D0*(1.D0+xi)
    dNideta(3) =  0.25D0*(1.D0+xi)
    dNideta(4) =  0.25D0*(1.D0-xi)
  end if

  if (present(d2Nidxi2) .eq. .true.) then
    d2Nidxi2(1:4) = 0.D0
  end if

  if (present(d2Nidxideta) .eq. .true.) then
    d2Nidxideta(1) =  0.25D0
    d2Nidxideta(2) = -0.25D0
    d2Nidxideta(3) =  0.25D0
    d2Nidxideta(4) = -0.25D0
  end if

  if (present(d2Nidetadxi) .eq. .true.) then
    d2Nidetadxi(1) =  0.25D0
    d2Nidetadxi(2) = -0.25D0
    d2Nidetadxi(3) =  0.25D0
    d2Nidetadxi(4) = -0.25D0
  end if

  if (present(d2Nideta2) .eq. .true.) then
    d2Nideta2(1:4) = 0.D0
  end if
!
! =================================================================================================
!
! Error handling
!
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_ansatzfunction_xieta'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

end subroutine quad4_ansatzfunction_xieta
