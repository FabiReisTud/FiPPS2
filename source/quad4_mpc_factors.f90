!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
! =================================================================================================
!
!> @brief
!> Calculates MPC factors for a 4-node shell element quad4
!
! =================================================================================================
subroutine quad4_mpc_factors(node_coords, xi, eta, factors)

  use mat_func

  implicit none
!
! =================================================================================================
!
! Interface
!
  interface
    subroutine quad4_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      double precision, intent(in)                              :: xi, eta
      double precision, dimension(4), optional, intent(out)     :: Ni
      double precision, dimension(4), optional, intent(out)     :: dNidxi, dNideta
      double precision, dimension(4), optional, intent(out)     :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
    end subroutine quad4_ansatzfunction_xieta
  end interface
!
! =================================================================================================
!
! Data types
!
  double precision, intent(in)                    :: xi, eta
  double precision, dimension(4,3), intent(in)    :: node_coords
  double precision, dimension(3,12), intent(out)  :: factors

  double precision, dimension(4)                  :: Ni, dNidxi, dNideta
  double precision                                :: dxdxi, dxdeta, dxdzeta, dydxi, dydeta, dydzeta, dzdxi, dzdeta, dzdzeta
  double precision, dimension(3,4)                :: normalVec
  double precision, dimension(4)                  :: xi_n, eta_n
  double precision, dimension(3,3)                :: jac, jacInv
  double precision, dimension(3,3)                :: transMat
  double precision, dimension(3,4)                :: n1
  double precision, dimension(9,12)               :: bt
  double precision, dimension(3,12)               :: BMat
  double precision, dimension(9,9)                :: expTransMat
  double precision, dimension(3,9)                :: Hmat
  double precision                                :: detJac
  double precision                                :: zeta, thickness
  integer                                         :: ii, jj, mm, nn, kk
  logical                                         :: ok_flag
!
! =================================================================================================
!
! Calculation
!
  xi_n(1) = -1.d0; eta_n(1) = -1.d0
  xi_n(2) =  1.d0; eta_n(2) = -1.d0
  xi_n(3) =  1.d0; eta_n(3) =  1.d0
  xi_n(4) = -1.d0; eta_n(4) =  1.d0

  do ii = 1,4
    call quad4_ansatzfunction_xieta(xi_n(ii), eta_n(ii), dNidxi=dNidxi, dNideta=dNideta)

    dxdxi  = SUM(dNidxi(1:4) *node_coords(1:4,1))
    dxdeta = SUM(dNideta(1:4)*node_coords(1:4,1))
    dydxi  = SUM(dNidxi(1:4) *node_coords(1:4,2))
    dydeta = SUM(dNideta(1:4)*node_coords(1:4,2))
    dzdxi  = SUM(dNidxi(1:4) *node_coords(1:4,3))
    dzdeta = SUM(dNideta(1:4)*node_coords(1:4,3))

    normalVec(1,ii) = dydxi*dzdeta - dzdxi*dydeta
    normalVec(2,ii) = dzdxi*dxdeta - dxdxi*dzdeta
    normalVec(3,ii) = dxdxi*dydeta - dydxi*dxdeta
    normalVec(:,ii) = normalVec(:,ii) / SQRT(DOT_PRODUCT(normalVec(:,ii),normalVec(:,ii)))
  end do

  Hmat = 0.d0
  Hmat(1,8) =  1.d0
  Hmat(2,7) = -1.d0
  Hmat(3,2) = -.5d0
  Hmat(3,4) =  .5d0

  call quad4_ansatzfunction_xieta(xi, eta, Ni=Ni, dNidxi=dNidxi, dNideta=dNideta)

  dxdxi   = 0.D0
  dxdeta  = 0.D0
  dxdzeta = 0.D0
  dydxi   = 0.D0
  dydeta  = 0.D0
  dydzeta = 0.D0
  dzdxi   = 0.D0
  dzdeta  = 0.D0
  dzdzeta = 0.D0

  thickness = 1.d0
  zeta = 0.d0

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

  transMat(1:3,1) = (/ dxdxi, dydxi, dzdxi /)
  transMat(1:3,1) = transMat(1:3,1) / SQRT(DOT_PRODUCT(transMat(1:3,1),transMat(1:3,1)))

  transMat(1:3,3) = (/ dydxi*dzdeta - dzdxi*dydeta, &
                       dzdxi*dxdeta - dxdxi*dzdeta, &
                       dxdxi*dydeta - dydxi*dxdeta /)
  transMat(1:3,3) = transMat(1:3,3) / SQRT(DOT_PRODUCT(transMat(1:3,3),transMat(1:3,3)))

  transMat(1,2) = transMat(2,3)*transMat(3,1) - transMat(3,3)*transMat(2,1)
  transMat(2,2) = transMat(3,3)*transMat(1,1) - transMat(1,3)*transMat(3,1)
  transMat(3,2) = transMat(1,3)*transMat(2,1) - transMat(2,3)*transMat(1,1)
  transMat(1:3,2) = transMat(1:3,2) / SQRT(DOT_PRODUCT(transMat(1:3,2),transMat(1:3,2)))

  do jj = 1,4
    n1(1,jj) = dNidxi(jj)
    n1(2,jj) = dNideta(jj)
    n1(3,jj) = 0.d0
  end do

  jacInv = matmul(transpose(transMat), jacInv)
  n1 = matmul(jacInv, n1)

  bt = 0.d0
  bt(1:3, 1: 4) = n1
  bt(4:6, 5: 8) = n1
  bt(7:9, 9:12) = n1

  do mm = 1,3
    do nn = 1,3
      do kk = 1,3
        expTransMat((nn-1)*3+kk,(mm-1)*3+kk) = transMat(mm,nn)
      end do
    end do
  end do

  bt = MatMul(expTransMat, bt)
  Bmat = MatMul(Hmat, bt)
  factors = MatMul(transMat,Bmat)

end subroutine quad4_mpc_factors
