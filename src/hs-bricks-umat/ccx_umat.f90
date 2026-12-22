!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                          Copyright (C) 2026 Jan Machacek
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> CalculiX entry point of the Hardening-Soil-MN-Bricks UMAT, the counterpart of user.for for Abaqus. The include
!> lines assemble the constitutive module and the UMAT interface in dependency order, so that this file alone
!> is compiled, in place of the stub umat.f of the CalculiX sources:
!>
!>   gfortran -O2 -frecursive -fopenmp -c <repository>/src/hs-bricks-umat/ccx_umat.f90 -o umat.o
!>
!> The model is called through the small-strain ABAQUS interface of CalculiX (umat_main.f, umat_abaqus.f): the
!> material name in the input file is ABAQUSHARDENING-SOIL-MN-BRICKS, CalculiX removes the prefix ABAQUS.
!> sdvini.f90 is not included: CalculiX brings its own sdvini.f, and the initial state variables can be given in
!> the input file (*Initial conditions, type=solution).
!
!>### History
!>* 22.12.2026, J. Machacek - Initial version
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

include '../numgeo-hs-bricks/precision_.f90'
include '../numgeo-hs-bricks/compatibility_numgeo_.f90'
include '../numgeo-hs-bricks/numgeo_hardening_soil_MN_bricks_.f90'
include 'umat.f90'
