!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                          Copyright (C) 2026 Jan Machacek
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 05.07.2026
!
! DESCRIPTION:
!> Abaqus user subroutine SDVINI: initial state variables of the Hardening-Soil-MN-Bricks UMAT, all zero
!> except the preconsolidation stress pp = statev(3) = 100.
!
!>### History
!>* 05.07.2026, J. Machacek - Initial version
!
!> References
!> This file is part of numgeo-hardening-soil-bricks, which is published in [1].
!
! [1] Machacek, J., Cocco, L. J., Cudny, M., 2026.
!     "Numgeo-hardening-soil-bricks: an open Fortran implementation of the Hardening Soil model with Matsuoka-Nakai
!     failure and BRICK small-strain stiffness."
!     SoftwareX 36, 103075. https://doi.org/10.1016/j.softx.2026.103075.
!
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~

subroutine sdvini(statev,coords,nstatv,ncrds,noel,npt,layer,kspt)
  implicit none
  
  integer, intent(in) :: nstatv, ncrds, noel, npt, layer, kspt
  real(8), intent(in) :: coords(ncrds)
  real(8), intent(inout) :: statev(nstatv)

  statev = 0.0d0

  ! initialize pop
  statev(3) = 100.0d0

end subroutine sdvini