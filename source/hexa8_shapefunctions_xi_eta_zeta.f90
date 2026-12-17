!
!  Shape functions of an 8-node trilinear hexahedral solid element.
!  Node numbering corresponds to the corner nodes 1-8 of the 20-node
!  hexahedral element (bottom face zeta=-1: 1,2,3,4; top face zeta=+1: 5,6,7,8).
!
subroutine hexa8_shapefunctions_xi_eta_zeta(xi,eta,zeta,Ni,dNidxi,dNideta,dNidzeta)
  implicit none
  double precision, intent(in)                                  :: xi, eta, zeta
  double precision, optional, intent(out), dimension(8)         :: Ni
  double precision, optional, intent(out), dimension(8)         :: dNidxi, dNideta, dNidzeta

  double precision :: xp, xm, ep, em, zp, zm
 !xi_plus         !xi_minus
  xp = 1.d0 + xi;  xm = 1.d0 - xi
  ep = 1.d0 + eta; em = 1.d0 - eta
  zp = 1.d0 + zeta; zm = 1.d0 - zeta

  if (present(Ni)) then
    Ni(1) = 0.125d0 * xm * em * zm
    Ni(2) = 0.125d0 * xp * em * zm
    Ni(3) = 0.125d0 * xp * ep * zm
    Ni(4) = 0.125d0 * xm * ep * zm
    Ni(5) = 0.125d0 * xm * em * zp
    Ni(6) = 0.125d0 * xp * em * zp
    Ni(7) = 0.125d0 * xp * ep * zp
    Ni(8) = 0.125d0 * xm * ep * zp
  end if

  if (present(dNidxi)) then
    dNidxi(1) = -0.125d0 * em * zm
    dNidxi(2) =  0.125d0 * em * zm
    dNidxi(3) =  0.125d0 * ep * zm
    dNidxi(4) = -0.125d0 * ep * zm
    dNidxi(5) = -0.125d0 * em * zp
    dNidxi(6) =  0.125d0 * em * zp
    dNidxi(7) =  0.125d0 * ep * zp
    dNidxi(8) = -0.125d0 * ep * zp
  end if

  if (present(dNideta)) then
    dNideta(1) = -0.125d0 * xm * zm
    dNideta(2) = -0.125d0 * xp * zm
    dNideta(3) =  0.125d0 * xp * zm
    dNideta(4) =  0.125d0 * xm * zm
    dNideta(5) = -0.125d0 * xm * zp
    dNideta(6) = -0.125d0 * xp * zp
    dNideta(7) =  0.125d0 * xp * zp
    dNideta(8) =  0.125d0 * xm * zp
  end if

  if (present(dNidzeta)) then
    dNidzeta(1) = -0.125d0 * xm * em
    dNidzeta(2) = -0.125d0 * xp * em
    dNidzeta(3) = -0.125d0 * xp * ep
    dNidzeta(4) = -0.125d0 * xm * ep
    dNidzeta(5) =  0.125d0 * xm * em
    dNidzeta(6) =  0.125d0 * xp * em
    dNidzeta(7) =  0.125d0 * xp * ep
    dNidzeta(8) =  0.125d0 * xm * ep
  end if

end subroutine hexa8_shapefunctions_xi_eta_zeta
