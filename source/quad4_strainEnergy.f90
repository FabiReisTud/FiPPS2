!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
! =================================================================================================
!
!> @brief
!> Calculates elementwise total strain energy for quad4 elements
!
! =================================================================================================
subroutine quad4_strainEnergy(nlay,Clay,Tlay,lth,tth,node_coords,nip,nop,opit,area,quad4_tse,disp_quad4,ntemps,ath,is_temperature,is_quad4temp)
! =================================================================================================
! Use
  use integration_schemes
  use mat_func

  implicit none
! =================================================================================================
! Interace
  interface
    subroutine quad4_ansatzfunction_xieta(xi, eta, Ni, dNidxi, dNideta, d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2)
      double precision, intent(in)                              :: xi, eta
      double precision, dimension(4), optional, intent(out)     :: Ni
      double precision, dimension(4), optional, intent(out)     :: dNidxi, dNideta
      double precision, dimension(4), optional, intent(out)     :: d2Nidxi2, d2Nidxideta, d2Nidetadxi, d2Nideta2
    end subroutine quad4_ansatzfunction_xieta
  end interface
! =================================================================================================
! Datatypes
  integer, intent(in)                               :: nlay
  double precision, intent(in)                      :: Clay(6,6,nlay)
  double precision, intent(in)                      :: Tlay(6,6,nlay)
  double precision, intent(in)                      :: lth(nlay)
  double precision, intent(in)                      :: tth
  double precision, intent(in)                      :: node_coords(4,3)
  integer, intent(in)                               :: nip
  integer, intent(in)                               :: nop(nlay)
  integer, intent(in)                               :: opit
  double precision, intent(in)                      :: area
  double precision, dimension(24), intent(in)       :: disp_quad4
  double precision, intent(in)                      :: ntemps(4)
  double precision, intent(in)                      :: ath(6,nlay)
  logical, intent(in)                               :: is_temperature
  logical, intent(in)                               :: is_quad4temp

  double precision, intent(out)                     :: quad4_tse

  double precision, dimension(3,4)                  :: normalVec
  double precision, dimension(4,3,3)                :: nodeTransMat
  double precision, dimension(:), allocatable       :: xi_vec, eta_vec, zeta_vec, w_xi, w_eta, w_zeta
  double precision, dimension(24)                   :: reorderedDispl
  double precision, dimension(6)                    :: Nc
  double precision, dimension(4)                    :: Ni
  double precision, dimension(3,3)                  :: jac
  double precision, dimension(3)                    :: xElem
  double precision, dimension(3,3)                  :: transMat
  double precision, dimension(3,3,4)                :: nodeTransMat2
  double precision, dimension(24,6)                 :: bMat
  double precision, dimension(6,6)                  :: Cloc
  double precision, dimension(6)                    :: totstrain, mechstrain
  double precision                                  :: k, detJac
  integer                                           :: numIntPointsIP, numIntPointsOoP
  double precision                                  :: zeta_elem, lth_sum
  integer                                           :: iLay
  integer                                           :: ii, jj
  integer                                           :: err_code=0
! =================================================================================================
! Calculation
  do jj = 1,6
    do ii = 1,4
      reorderedDispl((jj-1)*4+ii) = disp_quad4((ii-1)*6+jj)
    end do
  end do

  call quad4_normals(node_coords,normalVec,nodeTransMat,nodeTransMat2)

  quad4_tse = 0.d0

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

      k = MAX(1.2d0, 1.d0+0.2d0*area/(25.d0*tth**2))
      Cloc(1:6,1:6) = Clay(1:6,1:6,iLay)
      Cloc(5,5) = Cloc(5,5) / k
      Cloc(6,6) = Cloc(6,6) / k
      Cloc = matmul(transpose(Tlay(1:6,1:6,iLay)),matmul(Cloc,Tlay(1:6,1:6,iLay)))

      do jj = 1,numIntPointsOoP
        zeta_elem = (2.d0*lth_sum - lth(iLay) - tth)/tth + lth(iLay)/tth*zeta_vec(jj)

        call quad4_ansatzfunction_xieta(xi_vec(ii), eta_vec(ii), Ni=Ni)
        call quad4_bmat(xi_vec(ii), eta_vec(ii), zeta_elem, node_coords, tth, normalVec, nodeTransMat, bmat, detJac, Jac, transMat)

        totstrain(1:6) = MatMul(transpose(Bmat),reorderedDispl)

        if ((is_temperature == .true.) .or. (is_quad4temp == .true.)) then
          mechstrain(1:6) = totstrain(1:6) - SUM(ntemps(1:4)*Ni(1:4)) * ath(1:6,iLay)
        else
          mechstrain = totstrain
        end if
        mechstrain(3) = 0.d0

        Nc = MatMul(Cloc,totstrain)

        quad4_tse = quad4_tse + detJac*w_xi(ii)*w_eta(ii)*w_zeta(jj)*lth(iLay)/tth*0.5d0*dot_product(Nc, totstrain)

        if (detJac < 0.d0) then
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
! =================================================================================================
! Error handling
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_strainEnergy'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_strainEnergy
