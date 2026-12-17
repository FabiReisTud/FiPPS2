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
!> Calculation of the B-Matrix for a 4-node bilinear shell element quad4
!
! =================================================================================================
subroutine quad4_bmat(xi, eta, zeta, node_coords, thickness, normalVec, nodeTransMat, bmat, detJac, Jac, transMat)

  use mat_func

  implicit none
!
! =================================================================================================
!
! Interface
!
  interface
    subroutine quad4_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      double precision, intent(in)                                  :: xi, eta
      double precision, dimension(4), optional, intent(out)         :: Ni
      double precision, dimension(4), optional, intent(out)         :: dNidxi, dNideta
      double precision, dimension(4), optional, intent(out)         :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
    end subroutine quad4_ansatzfunction_xieta
  end interface
!
! =================================================================================================
!
! Data Types
!
  double precision, intent(in)                      :: xi
  double precision, intent(in)                      :: eta
  double precision, intent(in)                      :: zeta
  double precision, dimension(4,3), intent(in)      :: node_coords
  double precision, intent(in)                      :: thickness
  double precision, dimension(4,3,3), intent(in)    :: nodeTransMat

  double precision, dimension(24,6), intent(out)    :: bMat
  double precision, dimension(3,3), intent(out)     :: jac
  double precision, intent(out)                     :: detJac

  double precision, dimension(4)                    :: Ni, dNidxi,dNideta
  double precision                                  :: dxdxi, dxdeta, dxdzeta, dydxi, dydeta, dydzeta, dzdxi, dzdeta, dzdzeta
  double precision, dimension(3,4)                  :: normalVec
  double precision, dimension(3,3)                  :: jacInv
  double precision, dimension(3,3), intent(in)      :: transMat
  double precision, dimension(4,3)                  :: n1, n2
  double precision, dimension(4,3)                  :: D, E
  double precision                                  :: coeff, sumT
  integer, parameter                                :: p(6,3) = reshape((/ 1,0,0,2,0,3, 0,2,0,1,3,0, 0,0,3,0,2,1 /), (/6,3/))
  integer                                           :: a, c, i, k, r, s
  logical                                           :: ok_flag
!
! =================================================================================================
!
! Calculation
!
  call quad4_ansatzfunction_xieta(xi, eta, Ni=Ni, dNidxi=dNidxi, dNideta=dNideta)

  dxdxi   = SUM(dNidxi(1:4) * (node_coords(1:4,1) + thickness/2.d0*zeta*normalVec(1,1:4)))
  dxdeta  = SUM(dNideta(1:4)* (node_coords(1:4,1) + thickness/2.d0*zeta*normalVec(1,1:4)))
  dxdzeta = SUM(Ni(1:4)*thickness/2.d0*normalVec(1,1:4))

  dydxi   = SUM(dNidxi(1:4) * (node_coords(1:4,2) + thickness/2.d0*zeta*normalVec(2,1:4)))
  dydeta  = SUM(dNideta(1:4)* (node_coords(1:4,2) + thickness/2.d0*zeta*normalVec(2,1:4)))
  dydzeta = SUM(Ni(1:4)*thickness/2.d0*normalVec(2,1:4))

  dzdxi   = SUM(dNidxi(1:4) * (node_coords(1:4,3) + thickness/2.d0*zeta*normalVec(3,1:4)))
  dzdeta  = SUM(dNideta(1:4)* (node_coords(1:4,3) + thickness/2.d0*zeta*normalVec(3,1:4)))
  dzdzeta = SUM(Ni(1:4)*thickness/2.d0*normalVec(3,1:4))

  jac(1,1) =   dxdxi; jac(1,2) =   dydxi; jac(1,3) =   dzdxi
  jac(2,1) =  dxdeta; jac(2,2) =  dydeta; jac(2,3) =  dzdeta
  jac(3,1) = dxdzeta; jac(3,2) = dydzeta; jac(3,3) = dzdzeta

  call m33inv(jac, jacInv, detJac, ok_flag)

  jacInv = matmul(transpose(transMat), jacInv)

  n1(1:4,1) = dNidxi(1:4)
  n1(1:4,2) = dNideta(1:4)
  n1(1:4,3) = 0.d0

  n2(1:4,1) = 0.5d0 * thickness * dNidxi(1:4)  * zeta
  n2(1:4,2) = 0.5d0 * thickness * dNideta(1:4) * zeta
  n2(1:4,3) = 0.5d0 * thickness * Ni(1:4)

  do s = 1,3
    do i = 1,4
      D(i,s) = jacInv(s,1)*n1(i,1) + jacInv(s,2)*n1(i,2) + jacInv(s,3)*n1(i,3)
      E(i,s) = jacInv(s,1)*n2(i,1) + jacInv(s,2)*n2(i,2) + jacInv(s,3)*n2(i,3)
    end do
  end do

  bMat = 0.d0
  do c = 1,6
    ! Translation blocks (rows 1:12)
    do a = 1,3
      do i = 1,4
        sumT = 0.d0
        do s = 1,3
          if (p(c,s) > 0) then
            sumT = sumT + transMat(a,s) * D(i,p(c,s))
          end if
        end do
        bMat((a-1)*4+i,c) = sumT
      end do
    end do

    ! Rotation blocks (rows 13:24)
    do r = 1,3
      do i = 1,4
        sumT = 0.d0
        do s = 1,3
          if (p(c,s) > 0) then
            coeff = 0.d0
            do k = 1,3
              coeff = coeff + transMat(k,s) * nodeTransMat(i,k,r)
            end do
            sumT = sumT + coeff * E(i,p(c,s))
          end if
        end do
        bMat(12+(r-1)*4+i,c) = sumT
      end do
    end do
  end do

end subroutine quad4_bmat
