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
!> Calculates the nodal coordinate systems for a 4-node shell element quad4
!
! =================================================================================================
subroutine quad4_normals(node_coords,normalVec,nodeTransMat,nodeTransMat2)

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
  double precision, intent(in)                      :: node_coords(4,3)
  double precision, dimension(3,4), intent(out)     :: normalVec
  double precision, dimension(4,3,3), intent(out)   :: nodeTransMat
  double precision, dimension(3,3,4), intent(out)   :: nodeTransMat2

  double precision, dimension(4)                    :: dNidxi,dNideta
  double precision                                  :: dxdxi, dxdeta, dydxi, dydeta, dzdxi, dzdeta
  double precision, dimension(4)                    :: xi_n, eta_n
  double precision, dimension(3)                    :: x_loc, y_loc, z_loc
  integer                                           :: ii
  integer                                           :: err_code=0
  double precision, parameter                       :: eps_natKoord = 0.001d0
!
! =================================================================================================
!
! Calculation
!
  xi_n(1) = -1.d0+eps_natKoord; eta_n(1) = -1.d0+eps_natKoord
  xi_n(2) =  1.d0-eps_natKoord; eta_n(2) = -1.d0+eps_natKoord
  xi_n(3) =  1.d0-eps_natKoord; eta_n(3) =  1.d0-eps_natKoord
  xi_n(4) = -1.d0+eps_natKoord; eta_n(4) =  1.d0-eps_natKoord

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

    x_loc(1) = dxdxi
    x_loc(2) = dydxi
    x_loc(3) = dzdxi
    x_loc = x_loc / SQRT(DOT_PRODUCT(x_loc,x_loc))

    z_loc(1:3) = normalVec(1:3,ii)

    y_loc(1) = z_loc(2)*x_loc(3) - x_loc(2)*z_loc(3)
    y_loc(2) = z_loc(3)*x_loc(1) - x_loc(3)*z_loc(1)
    y_loc(3) = z_loc(1)*x_loc(2) - x_loc(1)*z_loc(2)
    y_loc = y_loc / SQRT(DOT_PRODUCT(y_loc,y_loc))

    nodeTransMat(ii,1:3,1) = -y_loc(1:3)
    nodeTransMat(ii,1:3,2) =  x_loc(1:3)
    nodeTransMat(ii,1:3,3) = 0.d0

    nodeTransMat2(1:3,1,ii) = x_loc(1:3)
    nodeTransMat2(1:3,2,ii) = y_loc(1:3)
    nodeTransMat2(1:3,3,ii) = z_loc(1:3)

    nodeTransMat(ii,1:3,1:3) = matmul(nodeTransMat(ii,1:3,1:3),transpose(nodeTransMat2(1:3,1:3,ii)))
  end do
!
! =================================================================================================
!
! Error handling
!
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_normals'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_normals
