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
!> Calculates the strains for a 4-node shell element quad4 at all integration points
!
! =================================================================================================
subroutine quad4_ip_strain (node_coords, disp_quad4, zeta, nip, tth, area, C31, C32, C33, C34, ntemps, ath, strain, is_temperature, is_quad4temp)
! =================================================================================================
! use
!
  use integration_schemes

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
  double precision, intent(in)                      :: disp_quad4(24)
  double precision, intent(in)                      :: zeta
  integer, intent(in)                               :: nip
  double precision, intent(in)                      :: tth
  double precision, intent(in)                      :: area
  double precision, intent(in)                      :: C31
  double precision, intent(in)                      :: C32
  double precision, intent(in)                      :: C33
  double precision, intent(in)                      :: C34
  double precision, intent(in)                      :: ntemps(4)
  double precision, intent(in)                      :: ath(6)
  logical, intent(in)                               :: is_temperature
  logical, intent(in)                               :: is_quad4temp

  double precision, dimension(nip*nip,6), intent(out)   :: strain

  double precision, dimension(4)                    :: Ni
  double precision, dimension(3,4)                  :: normalVec
  double precision, dimension(4,3,3)                :: nodeTransMat
  double precision, dimension(:), allocatable       :: xi_vec, eta_vec, w_xi, w_eta
  double precision, dimension(3,3,4)                :: nodeTransMat2
  double precision, dimension(24,6)                 :: bMat
  double precision, dimension(3,3)                  :: Jac
  double precision, dimension(3)                    :: xElem
  double precision                                  :: k, detJac
  integer                                           :: ii, jj
  integer                                           :: numIntPointsIP
  double precision, dimension(3,3)                  :: transMat
  double precision, dimension(24)                   :: reorderedDispl
  double precision, dimension(6)                    :: eps_th
  integer                                           :: err_code=0
!
! =================================================================================================
!
! Calculation
!
  do jj = 1,6
    do ii = 1,4
      reorderedDispl((jj-1)*4+ii) = disp_quad4((ii-1)*6+jj)
    end do
  end do

  call quad4_normals(node_coords,normalVec,nodeTransMat,nodeTransMat2)

  xElem(1) = node_coords(2,1) - node_coords(1,1)
  xElem(2) = node_coords(2,2) - node_coords(1,2)
  xElem(3) = node_coords(2,3) - node_coords(1,3)

  numIntPointsIP = nip*nip
  allocate(xi_vec(numIntPointsIP), eta_vec(numIntPointsIP))
  allocate(  w_xi(numIntPointsIP),   w_eta(numIntPointsIP))

  call integration_points_2d(nip, "Gauss",  xi_vec, w_xi, &
                             nip, "Gauss", eta_vec, w_eta)

  k = MAX(1.2d0, 1.d0+0.2d0*area/(25.d0*tth**2))

  do ii = 1,numIntPointsIP
    call quad4_ip_coordsys(node_coords, xi_vec(ii), eta_vec(ii), xElem, transMat)
    call quad4_ansatzfunction_xieta(xi_vec(ii), eta_vec(ii), Ni=Ni)
    call quad4_bmat(xi_vec(ii), eta_vec(ii), zeta, node_coords, tth, normalVec, nodeTransMat, bmat, detJac, Jac, transMat)

    strain(ii,1:6) = MatMul(transpose(Bmat),reorderedDispl)

    strain(ii,3)   = - C31/C33 * strain(ii,1) - C32/C33 * strain(ii,2) - C34/C33 * strain(ii,4)
    strain(ii,5)   = strain(ii,5)/k
    strain(ii,6)   = strain(ii,6)/k

    if ((is_temperature == .true.) .or. (is_quad4temp == .true.)) then
      eps_th(1:6)  = SUM(ntemps(1:4)*Ni(1:4)) * ath(1:6)
      strain(ii,3) = - C31/C33 * (strain(ii,1) - eps_th(1)) - C32/C33 * (strain(ii,2) - eps_th(2)) - C34/C33 * (strain(ii,4) - eps_th(4))
      strain(ii,1:6) = strain(ii,1:6) - eps_th(1:6)
    end if
  end do

  deallocate(xi_vec, eta_vec)
  deallocate(  w_xi,   w_eta)
!
! =================================================================================================
!
! Error handling
!
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_ip_strain'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_ip_strain
