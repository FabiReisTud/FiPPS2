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
!> Calculates element stiffness matrix for layered 4-node shell element quad4
!
! =================================================================================================
subroutine quad4_stiff(nlay,Clay,Tlay,lth,tth,pStiff,node_coords,nip,nop,opit,area,quad4Num,elemNum,quad4_K)
! =================================================================================================
! Use
  use integration_schemes
! =================================================================================================
! Data types
  implicit none

  integer, intent(in)                               :: nlay
  double precision, intent(in)                      :: Clay(6,6,nlay)
  double precision, intent(in)                      :: Tlay(6,6,nlay)
  double precision, intent(in)                      :: lth(nlay)
  double precision, intent(in)                      :: tth
  double precision, intent(in)                      :: pStiff
  double precision, intent(in)                      :: node_coords(4,3)
  integer, intent(in)                               :: nip
  integer, intent(in)                               :: nop(nlay)
  integer, intent(in)                               :: opit
  double precision, intent(in)                      :: area
  integer, intent(in)                               :: quad4Num
  integer, intent(in)                               :: elemNum

  double precision, dimension(24,24), intent(out)   :: quad4_K

  double precision, dimension(3,4)                  :: normalVec
  double precision, dimension(4,3,3)                :: nodeTransMat
  double precision, dimension(:), allocatable       :: xi_vec, eta_vec, zeta_vec, w_xi, w_eta, w_zeta
  double precision, dimension(24,24)                :: quad4_Kt
  double precision, dimension(3,3,4)                :: nodeTransMat2
  double precision, dimension(24,6)                 :: bMat
  double precision, dimension(6,6)                  :: Cloc
  double precision, dimension(3,3)                  :: Jac
  double precision, dimension(3)                    :: xElem
  double precision                                  :: k, detJac
  double precision                                  :: penaltyStiff
  double precision, dimension(4,4)                  :: Pmat
  double precision, dimension(12,12)                :: extPMat
  double precision, dimension(4,1)                  :: vec1
  double precision, dimension(1,4)                  :: vec2
  integer                                           :: ii, jj
  integer                                           :: numIntPointsIP, numIntPointsOoP
  integer                                           :: iLay
  double precision, dimension(3,3)                  :: transMat
  double precision                                  :: zeta_elem, lth_sum
  integer                                           :: err_code=0
  double precision, parameter                       :: eps_zRotStiff = 0.99999d0
  integer, dimension(24), parameter                 :: index = (/ 1, 7,13,19, 2, 8,14,20, 3, 9,15,21, 4,10,16,22, 5,11,17,23, 6,12,18,24 /)
! =================================================================================================
! Calculation
  call quad4_normals(node_coords,normalVec,nodeTransMat,nodeTransMat2)

  quad4_Kt = 0.d0

  xElem(1) = node_coords(2,1) - node_coords(1,1)
  xElem(2) = node_coords(2,2) - node_coords(1,2)
  xElem(3) = node_coords(2,3) - node_coords(1,3)

  numIntPointsIP = nip*nip
  allocate(xi_vec(numIntPointsIP), eta_vec(numIntPointsIP))
  allocate(  w_xi(numIntPointsIP),   w_eta(numIntPointsIP))

  call integration_points_2d(nip, "Gauss",  xi_vec, w_xi, &
                             nip, "Gauss", eta_vec, w_eta)

  do ii = 1,numIntPointsIP
    call quad4_ip_coordsys(node_coords, xi_vec(ii), eta_vec(ii), xElem, transMat)

    lth_sum = 0.d0

    do iLay = 1,nlay
      numIntPointsOoP = nop(iLay)
      allocate(zeta_vec(numIntPointsOoP))
      allocate(  w_zeta(numIntPointsOoP))

      if (opit .EQ. 93) then
        call gauss_integration(numIntPointsOoP, zeta_vec, w_zeta)
      else if (opit .EQ. 91) then
        call simpson_integration(numIntPointsOoP, zeta_vec, w_zeta)
      else
        write(*,*) 'Unknown integration type'
        err_code = 2
        goto 9999
      end if

      lth_sum = lth_sum + lth(iLay)
      ! Transverse shear factor
      k = MAX(1.2d0, 1.d0+0.2d0*area/(25.d0*tth**2))
      ! Berechnen der C-Matrix
      Cloc(1:6,1:6) = Clay(1:6,1:6,iLay)
      Cloc(5,5) = Cloc(5,5) / k
      Cloc(6,6) = Cloc(6,6) / k
      Cloc = matmul(transpose(Tlay(1:6,1:6,iLay)),matmul(Cloc,Tlay(1:6,1:6,iLay)))

      do jj=1,numIntPointsOoP
        zeta_elem = (2.d0*lth_sum - lth(iLay) - tth)/tth + lth(iLay)/tth*zeta_vec(jj)
        call quad4_bmat(xi_vec(ii), eta_vec(ii), zeta_elem, node_coords, tth, normalVec, nodeTransMat, bmat, detJac, Jac, transMat)
        quad4_Kt = quad4_Kt + detJac*w_xi(ii)*w_eta(ii)*w_zeta(jj)*lth(iLay)/tth*MatMul(MatMul(Bmat,Cloc),transpose(Bmat))
        if (detJac < 0.d0) then
          write(*,*) 'for quad4 number:                    ', quad4Num
          write(*,*) 'element number:                       ', elemNum
          write(*,*) 'negative determinant of the jacobian: ', detJac
          err_code = 2
          goto 9999
        end if
      end do

      deallocate(zeta_vec)
      deallocate(  w_zeta)
    end do
  end do

  deallocate(xi_vec, eta_vec)
  deallocate(  w_xi,   w_eta)

  penaltyStiff = 0.d0
  do iLay = 1,nlay
    penaltyStiff = penaltyStiff + pStiff*lth(iLay)*area/100000.d0
  end do

  pMat = -penaltyStiff/7.d0*eps_zRotStiff
  do ii = 1,4
    pMat(ii,ii) = penaltyStiff
  end do

  do ii = 1,3
    vec1(1:4,1) = nodeTransMat2(ii,3,1:4)
    do jj = 1,3
      vec2(1,1:4) = nodeTransMat2(jj,3,1:4)
      extPMat((ii-1)*4+1:ii*4,(jj-1)*4+1:jj*4) = matmul(vec1,vec2)*pMat
    end do
  end do

  quad4_Kt(13:24,13:24) = quad4_Kt(13:24,13:24) + extPMat

  do ii = 1,24
    do jj = 1,24
      quad4_K(index(ii),index(jj)) = quad4_Kt(ii,jj)
    end do
  end do
! =================================================================================================
! Error handling
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_stiff'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_stiff
