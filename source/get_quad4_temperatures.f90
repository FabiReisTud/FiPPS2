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
! =================================================================================================
!
!> @brief
!> Subroutine computes or assignes the temperatures regarding to the specified
!> load case to each quad4 element.
! =================================================================================================
subroutine get_quad4_temperatures(fesim,lcID,quad4_temperatures)
! =================================================================================================
! use
!
use fesimulation_typen
!
! =================================================================================================
!
  implicit none
!
! =================================================================================================
!
! Data types
!
! Input
!
type(fe_simulation)                    :: fesim
integer, intent(in)                    :: lcID
!
! Output
!
double precision, dimension(size(fesim%elemente%quad4s,1)), intent(out) :: quad4_temperatures
!
! Internal
!
integer                                :: ii, jj, elem
double precision                       :: T_ref
integer                                :: err_code=0
!
! =================================================================================================
!
! Initialisation
!
 quad4_temperatures = 0.D0
 T_ref = 0.d0
!
! =================================================================================================
!
! Calculation
!
   do ii = 1,size(fesim%lasten%quad4temps,1)
     do jj = 1,size(fesim%lasten%loads,1)
       if ((fesim%lasten%loads(jj)%lcid .eq. lcID) .and. (fesim%lasten%loads(jj)%lidi .eq. fesim%lasten%quad4temps(ii)%lid) .and. (fesim%lasten%quad4temps(ii)%eid .eq. 0)) then
         T_ref = fesim%lasten%quad4temps(ii)%temp
       end if
     end do
   end do

   do ii=1,size(fesim%lasten%quad4temps,1)
     do jj = 1,size(fesim%lasten%loads,1)
       if((fesim%lasten%loads(jj)%lcid .eq. lcID) .and. (fesim%lasten%loads(jj)%lidi .eq. fesim%lasten%quad4temps(ii)%lid) .and. (fesim%lasten%quad4temps(ii)%eid .ne. 0)) then
         do elem = 1,size(fesim%elemente%quad4s,1)
           if (fesim%elemente%quad4s(elem)%eid .eq. fesim%lasten%quad4temps(ii)%eid) then
             quad4_temperatures(elem) = fesim%lasten%quad4temps(ii)%temp - T_ref
           end if
         end do
       end if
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
   write(*,*)                      'get_quad4_temperatures'
   write(*,'(A,I2)',advance='YES') ' Errorcode: ', err_code
   write(*,*)                      'exit program '
   stop
   
end if

return

end subroutine get_quad4_temperatures
