!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
! =================================================================================================
!
!> @brief
!> Calculates nodal temperature forces for the layered 4-node shell element quad4
!
! =================================================================================================
subroutine quad4s_temploadvec(nlay,Clay,Tlay,ath,lth,tth,node_coords,nip,nop,opit,ntemps,templvec)
! =================================================================================================
! Use
  use integration_schemes

  implicit none
! =================================================================================================
! Interface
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
  double precision, intent(in)                      :: ath(6,nlay)
  double precision, intent(in)                      :: lth(nlay)
  double precision, intent(in)                      :: tth
  double precision, intent(in)                      :: node_coords(4,3)
  integer, intent(in)                               :: nip
  integer, intent(in)                               :: nop(nlay)
  integer, intent(in)                               :: opit
  double precision, intent(in)                      :: ntemps(4)

  double precision, intent(out), dimension(24)      :: templvec

  double precision, dimension(4)                    :: Ni
  double precision, dimension(3,4)                  :: normalVec
  double precision, dimension(4,3,3)                :: nodeTransMat
  double precision, dimension(:), allocatable       :: xi_vec, eta_vec, zeta_vec, w_xi, w_eta, w_zeta
  double precision, dimension(3,3,4)                :: nodeTransMat2
  double precision, dimension(24,6)                 :: bMat
  double precision, dimension(24)                   :: templvect
  double precision, dimension(6,6)                  :: Cloc
  double precision, dimension(3,3)                  :: Jac
  double precision, dimension(3)                    :: xElem
  double precision                                  :: detJac
  integer                                           :: ii, jj
  integer                                           :: numIntPointsIP, numIntPointsOoP
  integer                                           :: iLay
  double precision, dimension(3,3)                  :: transMat
  double precision                                  :: zeta_elem, lth_sum
  double precision, dimension(6)                    :: eps_th
  integer                                           :: err_code=0
  integer, dimension(24), parameter                 :: index = (/ 1, 7,13,19, 2, 8,14,20, 3, 9,15,21, 4,10,16,22, 5,11,17,23, 6,12,18,24 /)
! =================================================================================================
! Calc
  call quad4_normals(node_coords,normalVec,nodeTransMat,nodeTransMat2)

  templvect = 0.d0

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
    call quad4_ansatzfunction_xieta(xi_vec(ii), eta_vec(ii), Ni=Ni)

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

      Cloc(1:6,1:6) = Clay(1:6,1:6,iLay)
      Cloc = matmul(transpose(Tlay(1:6,1:6,iLay)),matmul(Cloc,Tlay(1:6,1:6,iLay)))

      eps_th(1:6) = SUM(ntemps(1:4)*Ni(1:4)) * ath(1:6,iLay)

      do jj = 1,numIntPointsOoP
        zeta_elem = (2.d0*lth_sum - lth(iLay) - tth)/tth + lth(iLay)/tth*zeta_vec(jj)

        call quad4_bmat(xi_vec(ii), eta_vec(ii), zeta_elem, node_coords, tth, normalVec, nodeTransMat, bmat, detJac, Jac, transMat)

        templvect = templvect + detJac*w_xi(ii)*w_eta(ii)*w_zeta(jj)*lth(iLay)/tth*matmul(Bmat,matmul(Cloc,eps_th))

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

  do ii = 1,24
    templvec(index(ii)) = templvect(ii)
  end do
! =================================================================================================
! Err
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4s_temploadvec'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4s_temploadvec
