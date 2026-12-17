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
!> Calculation for the extrapolation matrix of a 4-node bilinear shell element
!
! =================================================================================================
subroutine quad4_result_extrapolation_transform (inplaneintppd, Transform)

  implicit none
! =================================================================================================
! Data types
  integer, intent(in)                             :: inplaneintppd
  double precision, dimension(:), intent(out)     :: Transform(4,inplaneintppd*inplaneintppd)

  double precision, parameter                    :: ggg = 1.D0 / 6.D0
  double precision                                :: aaa, bbb, ccc, ddd, hhh
! =================================================================================================
! Calculation
  Transform = 0.d0

  if (inplaneintppd .eq. 2) then !**** 2x2 integration points
    aaa = 1.D0 + (sqrt(3.D0) / 2.D0)
    bbb = (-0.5D0)
    ccc = 1.D0 - (sqrt(3.D0) / 2.D0)

    Transform(1,1) = aaa; Transform(1,2) = bbb; Transform(1,3) = bbb; Transform(1,4) = ccc
    Transform(2,1) = bbb; Transform(2,2) = aaa; Transform(2,3) = ccc; Transform(2,4) = bbb
    Transform(3,1) = ccc; Transform(3,2) = bbb; Transform(3,3) = bbb; Transform(3,4) = aaa
    Transform(4,1) = bbb; Transform(4,2) = ccc; Transform(4,3) = aaa; Transform(4,4) = bbb

  else if (inplaneintppd .eq. 3) then !**** 3x3 integration points (corner nodes only)
    aaa = (31.D0 + 10.D0*sqrt(15.D0)) / 36.D0
    bbb = (31.D0 - 10.D0*sqrt(15.D0)) / 36.D0
    ccc = -((1.D0 + 2.D0*sqrt(15.D0)) / 18.D0)
    ddd = -((1.D0 - 2.D0*sqrt(15.D0)) / 18.D0)
    hhh = -(5.D0 / 9.D0)

    Transform(1,1)=aaa;    Transform(1,2)=ccc;   Transform(1,3)=ggg**2; Transform(1,4)=ccc
    Transform(1,5)=hhh;    Transform(1,6)=ddd;   Transform(1,7)=ggg**2; Transform(1,8)=ddd
    Transform(1,9)=bbb
    Transform(2,1)=ggg**2; Transform(2,2)=ccc;   Transform(2,3)=aaa;    Transform(2,4)=ddd
    Transform(2,5)=hhh;    Transform(2,6)=ccc;   Transform(2,7)=bbb;    Transform(2,8)=ddd
    Transform(2,9)=ggg**2
    Transform(3,1)=bbb;    Transform(3,2)=ddd;   Transform(3,3)=ggg**2; Transform(3,4)=ddd
    Transform(3,5)=hhh;    Transform(3,6)=ccc;   Transform(3,7)=ggg**2; Transform(3,8)=ccc
    Transform(3,9)=aaa
    Transform(4,1)=ggg**2; Transform(4,2)=ddd;   Transform(4,3)=bbb;    Transform(4,4)=ccc
    Transform(4,5)=hhh;    Transform(4,6)=ddd;   Transform(4,7)=aaa;    Transform(4,8)=ccc
    Transform(4,9)=ggg**2
  end if

end subroutine quad4_result_extrapolation_transform
