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
!> control subroutine for computing element conduction matrix for quadratic
!> 8-node shell element
!
!> @details
!> control subroutine for computing element conduction matrix for quadratic
!> 8-node shell element
!
!> @author Fabian Reisener, TU Dresden, WM 2026
!
! =================================================================================================
subroutine sol3_tshell8_cond(fesim,node_coords,node_ids,tshell8Num,elemNum,k,thickness,tshell8_C)
! =================================================================================================
! use
!
 use integration_schemes
 use fesimulation_typen
!
! =================================================================================================
!
implicit none
!
! =================================================================================================
!
! Interfaces
interface
    subroutine quad8_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      double precision, intent(in)                              :: xi, eta
      double precision, dimension(8), optional, intent(out)     :: Ni
      double precision, dimension(8), optional, intent(out)     :: dNidxi, dNideta
      double precision, dimension(8), optional, intent(out)     :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
    end subroutine quad8_ansatzfunction_xieta
end interface
! =================================================================================================
!
! Data types
!
! Input
type(fe_simulation), intent(in)                   :: fesim
double precision, intent(in)                      :: node_coords(8,3)  !< (20,3)-Array containing global coordinates of element nodes
integer, intent(in)                               :: node_ids(8)       !< 20-Array containing all node-ids for eval of IP-temperature
integer, intent(in)                               :: tshell8Num        !< number of the lsolid20 element (only used for error messages)
integer, intent(in)                               :: elemNum            !< element number of the lsolid20 element (only used for error messages)
type(thermal_curve_type), intent(in)              :: k                  !< thermal curve of element
double precision, intent(in)                      :: thickness          !< shell thickness
!
! Output
double precision, intent(out), dimension(8,8)   :: tshell8_C !< 20x20-Element conduction matrix
!
! Internal
integer                                           :: err_code=0, ii, jj, kk, N
double precision, allocatable, dimension(:)       :: xi_ip, eta_ip
double precision, allocatable, dimension(:)       :: w_xi, w_eta
double precision, dimension(8)                    :: Ni, dNidxi, dNideta
double precision                                  :: weight
double precision                                  :: dxdxi, dxdeta, dydxi, dydeta, dzdxi, dzdeta
double precision                                  :: E, F, G, detg, dA
double precision                                  :: ginv11, ginv12, ginv22
double precision                                  :: c, T_ip
!
! =================================================================================================
!
! Initialisation
!
tshell8_C = 0.d0
!
! =================================================================================================
!
! Calculation
!
! Total number of integration points in Tsolid20-Element
N = 4

! allocate layer specific arrays for integration point values
allocate(xi_ip(N),eta_ip(N),w_xi(N),w_eta(N))

! set integration points and corresponding weights
call integration_points_2d(2,"Gauss",xi_ip,w_xi,2,"Gauss",eta_ip,w_eta)

! Loop over integration points
do ii=1,N
    ! Get the weight of the integration point
    weight = w_xi(ii)*w_eta(ii)
    ! Get the shape function and its derivatives at IP
    call quad8_ansatzfunction_xieta(xi_ip(ii), eta_ip(ii), Ni, dNidxi, dNideta)
    ! Get the temperature at the integration point by looking over all nodes of element
    if (allocated(fesim%thermal%temperature)) then
        T_ip = 0.d0
        do jj=1,8
            if (node_ids(jj) >= 1 .and. node_ids(jj) <= size(fesim%thermal%temperature)) then
                T_ip = T_ip + Ni(jj) * fesim%thermal%temperature(node_ids(jj)) ! Knotenanteil der IP-Temperatur hinzufügen
            end if
        end do
    else
        T_ip = fesim%thermal%tref ! IP-Temperatur wird ansonsten auf Referenztemperatur der Simulation gesetzt
    end if

    ! Wärmeleitungskoeffizient über Temperatur am IP holen
    c = thermal_curve_eval(k,T_ip)

     ! Tangent vectors of the midsurface
    dxdxi  = SUM(dNidxi(1:8)  * node_coords(1:8,1))
    dxdeta = SUM(dNideta(1:8) * node_coords(1:8,1))
    dydxi  = SUM(dNidxi(1:8)  * node_coords(1:8,2))
    dydeta = SUM(dNideta(1:8) * node_coords(1:8,2))
    dzdxi  = SUM(dNidxi(1:8)  * node_coords(1:8,3))
    dzdeta = SUM(dNideta(1:8) * node_coords(1:8,3))

    ! Covariant metric tensor g_ab = a_a . a_b
    E = dxdxi**2     + dydxi**2     + dzdxi**2
    F = dxdxi*dxdeta + dydxi*dydeta + dzdxi*dzdeta
    G = dxdeta**2    + dydeta**2    + dzdeta**2

    detg = E*G - F**2

    ! check if Element is malformed (degenerated / zero-area mapping)
    if (detg <= 0.d0) then
       write(*,*) 'for tshell8 number:                   ', tshell8Num
       write(*,*) 'element number:                       ', elemNum
       write(*,*) 'Integration point                     ', ii
       write(*,*) 'non-positive metric determinant:      ', detg
       err_code = 2
       goto 9999
    end if

    dA = sqrt(detg) ! area scaling of the mapping

    ! Inverse metric (contravariant)
    ginv11 =  G/detg
    ginv12 = -F/detg
    ginv22 =  E/detg

    ! Loop over all nodes, only upper triangle, rest is mirrored later
    do kk = 1,8
        do jj = 1,kk
            tshell8_C(jj,kk) = tshell8_C(jj,kk) + c*thickness*weight*dA * &
                ( dNidxi(jj) *ginv11*dNidxi(kk)                           &
                + dNidxi(jj) *ginv12*dNideta(kk)                          &
                + dNideta(jj)*ginv12*dNidxi(kk)                           &
                + dNideta(jj)*ginv22*dNideta(kk) )
        end do
    end do
end do

! remove very small values (<1e-10) and mirror matrix
do kk = 1, 8
    do jj = 1, kk
        if (abs(tshell8_C(jj,kk)) < 1.d-10) tshell8_C(jj,kk) = 0.d0
    end do
end do
do kk = 1, 8
    do jj = 1, kk-1
        tshell8_C(kk,jj) = tshell8_C(jj,kk)
    end do
end do

! cleanup
deallocate(xi_ip,eta_ip,w_xi,w_eta)
! =================================================================================================
!
! Error handling
!
9999 continue
!
if (err_code /= 0) then
!
   write(*,*)                      'An error occured in subroutine'
   write(*,*)                      'tshell8_cond'
   write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
   write(*,*)                      'exit program '
   stop
!
end if
!
return
!



end subroutine
