!
!  Shape functions of an 8-node trilinear hexahedral solid element and their
!  derivatives with respect to global coordinates.
!
subroutine hexa8_shapefunctions_x_y_z(xi,eta,zeta,node_coordinates,dNidx,dNidy,dNidz,detjac,jac)
  use mat_func
  implicit none

  interface
    subroutine hexa8_shapefunctions_xi_eta_zeta(xi, eta, zeta, Ni, dNidxi, dNideta, dNidzeta)
      double precision, intent(in)                                  :: xi, eta, zeta
      double precision, dimension(8), optional, intent(out)         :: Ni
      double precision, dimension(8), optional, intent(out)         :: dNidxi, dNideta, dNidzeta
    end subroutine hexa8_shapefunctions_xi_eta_zeta
  end interface

  double precision, intent(in)                  :: xi, eta, zeta
  double precision, intent(in)                  :: node_coordinates(8,3)
  double precision, intent(out)                 :: dNidx(8), dNidy(8), dNidz(8)
  double precision, intent(out)                 :: detjac
  double precision, intent(out)                 :: jac(3,3)

  double precision :: ijac(3,3)
  double precision :: dNidxi(8), dNideta(8), dNidzeta(8)
  double precision :: dNidx_nat(8,3)
  logical :: ok_flag
  integer :: j

  jac = 0.d0
  call hexa8_shapefunctions_xi_eta_zeta(xi,eta,zeta,dNidxi=dNidxi,dNideta=dNideta,dNidzeta=dNidzeta)

  do j = 1,8
    jac(1,1) = jac(1,1) + dNidxi(j)   * node_coordinates(j,1)
    jac(1,2) = jac(1,2) + dNidxi(j)   * node_coordinates(j,2)
    jac(1,3) = jac(1,3) + dNidxi(j)   * node_coordinates(j,3)
    jac(2,1) = jac(2,1) + dNideta(j)  * node_coordinates(j,1)
    jac(2,2) = jac(2,2) + dNideta(j)  * node_coordinates(j,2)
    jac(2,3) = jac(2,3) + dNideta(j)  * node_coordinates(j,3)
    jac(3,1) = jac(3,1) + dNidzeta(j) * node_coordinates(j,1)
    jac(3,2) = jac(3,2) + dNidzeta(j) * node_coordinates(j,2)
    jac(3,3) = jac(3,3) + dNidzeta(j) * node_coordinates(j,3)
  end do

  call M33INV (jac, ijac, detjac, OK_FLAG)

  do j = 1,8
    dNidx(j) = ijac(1,1) * dNidxi(j) + ijac(1,2) * dNideta(j) + ijac(1,3) * dNidzeta(j)
    dNidy(j) = ijac(2,1) * dNidxi(j) + ijac(2,2) * dNideta(j) + ijac(2,3) * dNidzeta(j)
    dNidz(j) = ijac(3,1) * dNidxi(j) + ijac(3,2) * dNideta(j) + ijac(3,3) * dNidzeta(j)
  end do

end subroutine hexa8_shapefunctions_x_y_z
