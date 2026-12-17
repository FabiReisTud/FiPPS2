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
!> Calculates the transformation matrix from the element coordinate system at the integration point
!> to the global system
!
! =================================================================================================
subroutine quad4_ip_coordsys(node_coords, xi, eta, xElem, transMat)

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
  double precision                                  :: xi
  double precision                                  :: eta
  double precision, dimension(3)                    :: xElem
  double precision, dimension(3,3), intent(out)     :: transMat

  double precision, dimension(4)                    :: dNidxi,dNideta
  double precision                                  :: dxdxi, dxdeta, dydxi, dydeta, dzdxi, dzdeta
  double precision, dimension(3)                    :: x_loc, y_loc, z_loc
  integer                                           :: err_code=0
!
! =================================================================================================
!
! Calculation
!
  call quad4_ansatzfunction_xieta(xi, eta, dNidxi=dNidxi, dNideta=dNideta)

  dxdxi  = SUM(dNidxi(1:4) *node_coords(1:4,1))
  dxdeta = SUM(dNideta(1:4)*node_coords(1:4,1))
  dydxi  = SUM(dNidxi(1:4) *node_coords(1:4,2))
  dydeta = SUM(dNideta(1:4)*node_coords(1:4,2))
  dzdxi  = SUM(dNidxi(1:4) *node_coords(1:4,3))
  dzdeta = SUM(dNideta(1:4)*node_coords(1:4,3))

  z_loc(1) = dydxi*dzdeta - dzdxi*dydeta
  z_loc(2) = dzdxi*dxdeta - dxdxi*dzdeta
  z_loc(3) = dxdxi*dydeta - dydxi*dxdeta
  z_loc(:) = z_loc(:) / SQRT(DOT_PRODUCT(z_loc(:),z_loc(:)))

  y_loc(1) = z_loc(2)*xElem(3) - xElem(2)*z_loc(3)
  y_loc(2) = z_loc(3)*xElem(1) - xElem(3)*z_loc(1)
  y_loc(3) = z_loc(1)*xElem(2) - xElem(1)*z_loc(2)
  y_loc = y_loc / SQRT(DOT_PRODUCT(y_loc,y_loc))

  x_loc(1) = y_loc(2)*z_loc(3) - z_loc(2)*y_loc(3)
  x_loc(2) = y_loc(3)*z_loc(1) - z_loc(3)*y_loc(1)
  x_loc(3) = y_loc(1)*z_loc(2) - z_loc(1)*y_loc(2)
  x_loc = x_loc / SQRT(DOT_PRODUCT(x_loc,x_loc))

  transMat(1:3,1) = x_loc(1:3)
  transMat(1:3,2) = y_loc(1:3)
  transMat(1:3,3) = z_loc(1:3)
! =================================================================================================
!
! Error handling
!
  9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_ip_coordsys'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_ip_coordsys
