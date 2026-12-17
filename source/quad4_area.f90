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
!> Calculates the area of the reference surface of a quad4 finite shell element
!
! =================================================================================================
subroutine quad4_area(node_coords,area)

  use integration_schemes
  use konstanten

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

  double precision, dimension(4,3), intent(in)    :: node_coords
  double precision, intent(out)                   :: area

  double precision, dimension(4)                  :: dNidxi,dNideta
  double precision                                :: dxdxi, dxdeta, dydxi, dydeta, dzdxi, dzdeta
  double precision, dimension(:), allocatable     :: xi_vec, eta_vec, w_xi, w_eta
  double precision                                :: Exieta, Fxieta, Gxieta
  integer                                         :: ii
  integer                                         :: numgausspoints

  !*****************************************************
  ! Integration
  !*****************************************************
  numgausspoints = 2*2
  allocate(xi_vec(numgausspoints), eta_vec(numgausspoints))
  allocate(  w_xi(numgausspoints),   w_eta(numgausspoints))

  call integration_points_2d(2, "Gauss",  xi_vec, w_xi, &
                             2, "Gauss", eta_vec, w_eta)
  ! Berechnung der Fläche des Elements
  ! Sollte eventuell mit einer 3x3 Integration durchgeführt werden
  
  area = 0.d0
  do ii = 1,numgausspoints
    call quad4_ansatzfunction_xieta(xi_vec(ii), eta_vec(ii), dNidxi=dNidxi, dNideta=dNideta)

    dxdxi  = SUM(dNidxi(1:4) *node_coords(1:4,1))
    dxdeta = SUM(dNideta(1:4)*node_coords(1:4,1))
    dydxi  = SUM(dNidxi(1:4) *node_coords(1:4,2))
    dydeta = SUM(dNideta(1:4)*node_coords(1:4,2))
    dzdxi  = SUM(dNidxi(1:4) *node_coords(1:4,3))
    dzdeta = SUM(dNideta(1:4)*node_coords(1:4,3))

    Exieta = dxdxi**2 + dydxi**2 + dzdxi**2
    Fxieta = dxdxi*dxdeta + dydxi*dydeta + dzdxi*dzdeta
    Gxieta = dxdeta**2 + dydeta**2 + dzdeta**2

    area = area + w_xi(ii)*w_eta(ii)*SQRT(Exieta*Gxieta-Fxieta**2)
  end do

  deallocate(xi_vec, eta_vec)
  deallocate(  w_xi,   w_eta)

end subroutine quad4_area
