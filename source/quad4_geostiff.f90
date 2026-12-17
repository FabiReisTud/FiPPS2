!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
! =================================================================================================
!
!> @brief
!> Calculates element geometric stiffness matrix for layered 4-node shell element quad4
!
! =================================================================================================
subroutine quad4_geostiff(nlay,Clay,Tlay,lth,tth,node_coords,nip,nop,opit,area,quad4_Kg,disp_quad4,ntemps,ath,is_temperature,is_quad4temp)
! =================================================================================================
! use
!  
  use integration_schemes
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
! Input
!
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
!
! Output
!
  double precision, dimension(24,24), intent(out)   :: quad4_Kg
!
! Internal
!
  double precision, dimension(4)                    :: Ni, dNidxi, dNideta
  double precision                                  :: dxdxi, dxdeta, dxdzeta, dydxi, dydeta, dydzeta, dzdxi, dzdeta, dzdzeta
  double precision, dimension(3,4)                  :: normalVec
  double precision, dimension(4,3,3)                :: nodeTransMat
  double precision, dimension(:), allocatable       :: xi_vec, eta_vec, zeta_vec, w_xi, w_eta, w_zeta
  double precision, dimension(24,24)                :: quad4_Kgt
  double precision, dimension(24)                   :: reorderedDispl
  double precision, dimension(6)                    :: Nc
  double precision, dimension(3,3)                  :: lambda
  double precision, dimension(9,9)                  :: Sm
  double precision, dimension(3,3)                  :: jac, jacInv
  double precision, dimension(3)                    :: xElem
  double precision, dimension(3,3)                  :: transMat
  double precision, dimension(3,3,4)                :: nodeTransMat2
  double precision, dimension(4,3)                  :: n1, n2
  double precision, dimension(24,9)                 :: bt
  double precision, dimension(6,9)                  :: Hmat
  double precision, dimension(6,24)                 :: bMat
  double precision, dimension(6,6)                  :: Cloc
  double precision, dimension(6)                    :: totstrain, eps_th, mechstrain
  double precision                                  :: k, detJac, t1, t2, coeff
  integer                                           :: numIntPointsIP, numIntPointsOoP
  double precision                                  :: zeta_elem, lth_sum
  integer                                           :: iLay
  integer                                           :: ii, jj, ll, dir, sdir, a, r, kk
  integer, dimension(24), parameter                 :: index = (/ 1, 7,13,19, 2, 8,14,20, 3, 9,15,21, 4,10,16,22, 5,11,17,23, 6,12,18,24 /)
  logical                                           :: ok_flag
  integer                                           :: err_code=0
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

  quad4_Kgt = 0.d0

  xElem(1) = node_coords(2,1) - node_coords(1,1)
  xElem(2) = node_coords(2,2) - node_coords(1,2)
  xElem(3) = node_coords(2,3) - node_coords(1,3)

  numIntPointsIP = nip*nip
  allocate(xi_vec(numIntPointsIP), eta_vec(numIntPointsIP))
  allocate(  w_xi(numIntPointsIP),   w_eta(numIntPointsIP))

  call integration_points_2d(nip, "Gauss",  xi_vec, w_xi, &
                             nip, "Gauss", eta_vec, w_eta)

  Hmat = 0.d0
  Hmat(1,1) = 1.d0
  Hmat(2,5) = 1.d0
  Hmat(3,9) = 1.d0
  Hmat(4,2) = 1.d0
  Hmat(4,4) = 1.d0
  Hmat(5,6) = 1.d0
  Hmat(5,8) = 1.d0
  Hmat(6,3) = 1.d0
  Hmat(6,7) = 1.d0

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

        call quad4_ansatzfunction_xieta(xi_vec(ii), eta_vec(ii), Ni=Ni, dNidxi=dNidxi, dNideta=dNideta)

        dxdxi   = SUM(dNidxi(1:4) * (node_coords(1:4,1) + tth/2.d0*zeta_elem*normalVec(1,1:4)))
        dxdeta  = SUM(dNideta(1:4)* (node_coords(1:4,1) + tth/2.d0*zeta_elem*normalVec(1,1:4)))
        dxdzeta = SUM(Ni(1:4)*tth/2.d0*normalVec(1,1:4))

        dydxi   = SUM(dNidxi(1:4) * (node_coords(1:4,2) + tth/2.d0*zeta_elem*normalVec(2,1:4)))
        dydeta  = SUM(dNideta(1:4)* (node_coords(1:4,2) + tth/2.d0*zeta_elem*normalVec(2,1:4)))
        dydzeta = SUM(Ni(1:4)*tth/2.d0*normalVec(2,1:4))

        dzdxi   = SUM(dNidxi(1:4) * (node_coords(1:4,3) + tth/2.d0*zeta_elem*normalVec(3,1:4)))
        dzdeta  = SUM(dNideta(1:4)* (node_coords(1:4,3) + tth/2.d0*zeta_elem*normalVec(3,1:4)))
        dzdzeta = SUM(Ni(1:4)*tth/2.d0*normalVec(3,1:4))

        jac(1,1) =   dxdxi; jac(1,2) =   dydxi; jac(1,3) =   dzdxi
        jac(2,1) =  dxdeta; jac(2,2) =  dydeta; jac(2,3) =  dzdeta
        jac(3,1) = dxdzeta; jac(3,2) = dydzeta; jac(3,3) = dzdzeta

        call m33inv(jac, jacInv, detJac, ok_flag)
        jacInv = matmul(transpose(transMat), jacInv)

        n1(1:4,1) = dNidxi(1:4)
        n1(1:4,2) = dNideta(1:4)
        n1(1:4,3) = 0.d0

        n2(1:4,1) = 0.5d0 * tth * dNidxi(1:4)  * zeta_elem
        n2(1:4,2) = 0.5d0 * tth * dNideta(1:4) * zeta_elem
        n2(1:4,3) = 0.5d0 * tth * Ni(1:4)

        bt = 0.d0
        do ll = 1,9
          dir = (ll-1)/3 + 1
          sdir = mod(ll-1,3) + 1
          do a = 1,4
            t1 = jacInv(sdir,1)*n1(a,1) + jacInv(sdir,2)*n1(a,2) + jacInv(sdir,3)*n1(a,3)
            t2 = jacInv(sdir,1)*n2(a,1) + jacInv(sdir,2)*n2(a,2) + jacInv(sdir,3)*n2(a,3)
            do kk = 1,3
              bt((kk-1)*4+a, ll) = transMat(kk,dir)*t1
            end do
            do r = 1,3
              coeff = 0.d0
              do kk = 1,3
                coeff = coeff + transMat(kk,dir)*nodeTransMat(a,kk,r)
              end do
              bt(12+(r-1)*4+a, ll) = coeff*t2
            end do
          end do
        end do

        bmat = MatMul(Hmat, transpose(bt))
        totstrain(1:6) = MatMul(bmat,reorderedDispl)

        if ((is_temperature == .true.) .or. (is_quad4temp == .true.)) then
          eps_th(1:6)  = SUM(ntemps(1:4)*Ni(1:4)) * ath(1:6,iLay)
          mechstrain(1:6) = totstrain(1:6) - eps_th(1:6)
        else
          mechstrain = totstrain
        end if
        mechstrain(3) = 0.d0

        Nc = MatMul(Cloc,mechstrain)

        lambda(1,1) = Nc(1); lambda(1,2) = Nc(4); lambda(1,3) = Nc(5)
        lambda(2,1) = Nc(4); lambda(2,2) = Nc(2); lambda(2,3) = Nc(6)
        lambda(3,1) = Nc(5); lambda(3,2) = Nc(6); lambda(3,3) = Nc(3)

        Sm = 0.d0
        Sm(1:3,1:3) = lambda
        Sm(4:6,4:6) = lambda
        Sm(7:9,7:9) = lambda

        quad4_Kgt = quad4_Kgt + detJac*w_xi(ii)*w_eta(ii)*w_zeta(jj)*lth(iLay)/tth*MatMul(MatMul(bt,Sm),transpose(bt))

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
    do jj = 1,24
      quad4_Kg(index(ii),index(jj)) = quad4_Kgt(ii,jj)
    end do
  end do
!
! =================================================================================================
!
! Error handling
!
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'quad4_geostiff'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine quad4_geostiff
