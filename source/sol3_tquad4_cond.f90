!
!  This program developed in FORTRAN is a Finite Element solver for linear-
!  static analyses as well as linearized stability analyses.
!
!  Copyright (C) 2024 TUD Dresden University of Technology
!
! =================================================================================================
!
!> @brief
!> control subroutine for computing element conduction matrix for 4-node shell element
!
! =================================================================================================
subroutine sol3_tquad4_cond(fesim,node_coords,node_ids,N,xi_ip,eta_ip,w_xi,w_eta,Ni,tquad4Num,elemNum,k,thickness,tquad4_C)
! =================================================================================================
! Use
  use integration_schemes
  use fesimulation_typen

  implicit none
! =================================================================================================
! Interfaces
  interface
    subroutine quad4_ansatzfunction_x_y_z(xi,eta,node_coordinates,dNidx,dNidy,dNidz,dA,jac)
      double precision                      :: xi
      double precision                      :: eta
      double precision, dimension(4,3)      :: node_coordinates
      double precision, intent(out), dimension(4) :: dNidx
      double precision, intent(out), dimension(4) :: dNidy
      double precision, intent(out), dimension(4) :: dNidz
      double precision, intent(out)               :: dA
      double precision, intent(out), dimension(3,3) :: jac
    end subroutine quad4_ansatzfunction_x_y_z
  end interface
! =================================================================================================
! Datatypes
  type(fe_simulation), intent(inout)                :: fesim
  double precision, intent(in)                      :: node_coords(4,3)
  integer, intent(in)                               :: node_ids(4)
  integer, intent(in)                               :: N
  double precision, intent(in)                      :: xi_ip(:),eta_ip(:),w_xi(:),w_eta(:)
  double precision, intent(in)                      :: Ni(:,:)
  integer, intent(in)                               :: tquad4Num
  integer, intent(in)                               :: elemNum
  type(thermal_curve_type), intent(in)              :: k
  double precision, intent(in)                      :: thickness
  double precision, intent(out), dimension(4,4)     :: tquad4_C

  integer                                           :: err_code=0, ii, jj, kk
  double precision, dimension(4)                    :: dNidx, dNidy, dNidz
  double precision, dimension(3,3)                  :: jac
  double precision                                  :: weight,dA, c, T_ip
! =================================================================================================
! Init
  tquad4_C = 0.d0
! =================================================================================================
! Calc
  do ii=1,N
    weight = w_xi(ii)*w_eta(ii)
    if (allocated(fesim%thermal%temperature)) then
      T_ip = 0.d0
      do jj=1,4
        if (node_ids(jj) >= 1 .and. node_ids(jj) <= size(fesim%thermal%temperature)) then
          T_ip = T_ip + Ni(ii,jj) * fesim%thermal%temperature(node_ids(jj))
        end if
      end do
    else
      T_ip = fesim%thermal%tref
    end if

    c = thermal_curve_eval(k,T_ip)

    call quad4_ansatzfunction_x_y_z(xi_ip(ii),eta_ip(ii),node_coords,dNidx,dNidy,dNidz,dA,jac)

    do kk = 1,4
      do jj = 1,kk
        tquad4_C(jj,kk) = tquad4_C(jj,kk) + c*thickness*weight*dA * &
            ( dNidx(jj) *dNidx(kk) + dNidy(jj) * dNidy(kk) + dNidz(jj) * dNidz(kk))
      end do
    end do
  end do

  do kk = 1,4
    do jj = 1,kk-1
      tquad4_C(kk,jj) = tquad4_C(jj,kk)
    end do
  end do
! =================================================================================================
! Err
9999 continue
  if (err_code /= 0) then
    write(*,*)                      'An error occured in subroutine'
    write(*,*)                      'sol3_tquad4_cond'
    write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
    write(*,*)                      'exit program '
    stop
  end if

  return

end subroutine sol3_tquad4_cond
