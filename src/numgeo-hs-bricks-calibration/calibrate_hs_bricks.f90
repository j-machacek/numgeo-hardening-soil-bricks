!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                          Copyright (C) 2026 Jan Machacek
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
! PROGRAM: calibrate_hs_bricks
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 02.07.2026
!
! DESCRIPTION:
!> Small standalone tool whose only task is to calibrate the internal constants of the
!> Hardening-Soil-MN-Bricks model from the primary material parameters, using the model's own
!> calibration routines. As in numgeo, the constants which are given as zero are determined and given
!> values are kept:
!>* alpha (props(13)) and Hpp (props(14)) of the cap, if both are zero:
!>  optimize_hs_bricks_internal_constants (a virtual oedometer test, see README);
!>* Eiref (props(12)), if it is zero: optimize_hs_bricks_initial_stiffness (a simulated drained triaxial
!>  test at sigma3 = pref which reproduces E50ref). If alpha and Hpp are zero as well, they are
!>  determined for every trial value of Eiref; otherwise the given alpha and Hpp are used.
!>
!> The program prompts for the path of a parameter file at the start, reads props(1:16) from
!> it, runs the calibration, and prints the determined constants back to the user.
!> The globalised Newton convergence history of alpha and Hpp is written to
!> hs_internal_constants_convergence.csv in the current working directory.
!> The calibrated constants are then copied into props(12) to props(14) of the real parameter file.
!>
!> The expected parameter file has exactly the format of example/parameters.inp:
!>
!>   <cmname>            free text, not evaluated
!>   16                  nprops, must be 16 for Hardening-Soil-MN-Bricks (or 17 with the optional
!>                       props(17) = tangent operator of the UMAT wrappers, which is not used here)
!>   E50
!>   Eoed
!>   Eur
!>   m
!>   c
!>   phi
!>   psi
!>   nu
!>   pref
!>   K0nc
!>   Rf
!>   Ei                  0: determined by the calibration
!>   alpha               0 (together with Hpp): determined by the calibration
!>   Hpp                 0 (together with alpha): determined by the calibration
!>   gamma07
!>   G0
!>
!> so an existing parameters.inp (with alpha = 0, Hpp = 0, as used to request automatic
!> calibration from numgeo/the UMAT wrapper) can be pointed to directly. Trailing text on a
!> value's line (as in the "set 0.0 for automatic calibration" comments of the example file) is
!> harmless: each value is read with a list-directed read of its own line, exactly as in
!> incrementalDriver.f, so anything after the number is simply ignored.
!>
!> gamma07 and G0 (props(15), props(16)) do not influence the calibrated constants (both virtual
!> tests are performed with the small-strain hardening enhancement fixed at H_i = 1, see
!> objective_function and simulate_triaxial_E50 in numgeo_hardening_soil_MN_bricks_.f90), but
!> material_collect_properties still validates them (G0 >= Gur_ref, gamma07 > 0), so both must be
!> present and consistent with the other parameters or the run will stop with a diagnostic message.
!
!>### History
!>* 02.07.2026, J. Machacek - Initial version
!>* 23.08.2026, J. Machacek - Write globalised Newton convergence history for review and reproducibility
!>* 10.11.2026, J. Machacek - Accept parameter files with the optional props(17) (tangent operator)
!>* 15.11.2026, J. Machacek - Constants given as zero are determined, as in numgeo: Eiref = 0 (optimize_hs_bricks_initial_stiffness), alpha = Hpp = 0; given alpha and Hpp are kept instead of being overwritten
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
program calibrate_hs_bricks

  use precision_, only: rk, ik
  use material_hardening_soil_MN_bricks_, only: optimize_hs_bricks_internal_constants, &
                                                optimize_hs_bricks_initial_stiffness

  implicit none

  integer(ik), parameter :: NPROPS_REQUIRED = 16
  integer(ik), parameter :: NPROPS_OPTIONAL = 17   ! with the optional props(17) = tangent operator (not used here)
  real(rk), parameter :: ZERO_TOL = 1.0e-6_rk      ! a constant up to this value counts as zero (as in numgeo)
  character(len=*), parameter :: HISTORY_FILE = 'hs_internal_constants_convergence.csv'

  character(len=256) :: filename
  character(len=256) :: cmname
  character(len=512) :: iomsg
  integer(ik) :: nprops, i, iu, ios
  real(rk), allocatable :: props(:)
  logical :: calibrate_ei                          ! Eiref is given as zero and determined here
  logical :: calibrate_cap                         ! alpha and Hpp are both given as zero and determined here

  write(*,'(a)') 'Hardening-Soil-MN-Bricks - calibration of the internal constants Ei, alpha and Hpp'
  write(*,'(a)') '===================================================================================='
  write(*,'(a)') 'This tool only determines the internal constants which are given as zero:'
  write(*,'(a)') 'Ei, and alpha together with Hpp. Given values are kept.'
  write(*,'(a)') ' '
  write(*,'(a)') 'Enter the path of the parameter file (same format as example/parameters.inp):'
  read(*,'(a)') filename
  filename = adjustl(filename)
  if (len_trim(filename) == 0) then
    error stop 'calibrate_hs_bricks: the parameter-file path must not be empty'
  end if

  open(newunit=iu, file=trim(filename), status='old', action='read', iostat=ios, iomsg=iomsg)
  if (ios /= 0) then
    write(*,'(a)') 'Error: could not open file "'//trim(filename)//'"'
    write(*,'(a)') 'Reason: '//trim(iomsg)
    error stop 1
  end if

  read(iu,'(a)',iostat=ios) cmname
  if (ios /= 0) then
    write(*,'(a)') 'Error: could not read the material name (first line) from the parameter file'
    error stop 1
  end if

  read(iu,*,iostat=ios) nprops
  if (ios /= 0) then
    write(*,'(a)') 'Error: could not read nprops (second line) from the parameter file'
    error stop 1
  end if

  if (nprops /= NPROPS_REQUIRED .and. nprops /= NPROPS_OPTIONAL) then
    write(*,'(a,i0,a,i0,a)') 'Error: the parameter file specifies nprops = ', nprops, &
                              ', but the Hardening-Soil-MN-Bricks model requires nprops = ', NPROPS_REQUIRED, &
                              ' (props(15) = gamma07, props(16) = G0ref must be present).'
    error stop 1
  end if

  allocate(props(nprops))

  do i = 1, nprops
    read(iu,*,iostat=ios) props(i)
    if (ios /= 0) then
      write(*,'(a,i0,a)') 'Error: could not read props(', i, ') from the parameter file'
      error stop 1
    end if
  end do

  close(iu)

  write(*,'(a)') ' '
  write(*,'(a)') 'Parameters read successfully.'

  ! The constants given as zero are determined, as numgeo does when it reads the material:
  ! Eiref = 0: Eiref such that a simulated drained triaxial test reproduces E50ref, together with alpha and Hpp
  ! if both are zero; Eiref > 0 and alpha = Hpp = 0: alpha and Hpp.
  calibrate_ei = props(12) <= ZERO_TOL
  calibrate_cap = props(13) <= ZERO_TOL .and. props(14) <= ZERO_TOL

  if (.not. calibrate_cap .and. (props(13) <= ZERO_TOL .or. props(14) <= ZERO_TOL)) then
    write(*,'(a)') 'Error: alpha (props(13)) and Hpp (props(14)) must both be zero (they are determined) or both be'
    write(*,'(a)') 'positive (they are kept).'
    error stop 1
  end if

  if (.not. calibrate_ei .and. .not. calibrate_cap) then
    write(*,'(a)') 'Nothing to determine: Ei, alpha and Hpp are given. Set Ei = 0 and/or alpha = Hpp = 0 in the'
    write(*,'(a)') 'parameter file to have them determined.'
    stop
  end if

  if (calibrate_ei) then
    if (calibrate_cap) then
      write(*,'(a)') 'Ei = 0: determining Ei (simulated drained triaxial test, alpha and Hpp for every trial value)...'
    else
      write(*,'(a)') 'Ei = 0: determining Ei (simulated drained triaxial test with the given alpha and Hpp)...'
    end if
    call optimize_hs_bricks_initial_stiffness(props, NPROPS_REQUIRED, calibrate_cap)
  end if

  ! alpha and Hpp for the given or determined Eiref, with the convergence history
  if (calibrate_cap) then
    write(*,'(a)') 'Running the globalised calibration of alpha and Hpp (virtual oedometer test)...'
    call optimize_hs_bricks_internal_constants(props, nprops, history_file=HISTORY_FILE)
  end if

  write(*,'(a)') ' '
  write(*,'(a)') 'Calibration complete:'
  if (calibrate_ei) write(*,'(a,es16.8)') '  Ei    (props(12)) = ', props(12)
  if (calibrate_cap) then
    write(*,'(a,es16.8)') '  alpha (props(13)) = ', props(13)
    write(*,'(a,es16.8)') '  Hpp   (props(14)) = ', props(14)
    write(*,'(a)') '  convergence history = '//HISTORY_FILE
  end if
  write(*,'(a)') ' '
  if (calibrate_ei .and. calibrate_cap) then
    write(*,'(a)') 'Copy these three values into props(12) to props(14) of your Hardening-Soil-MN-Bricks input.'
  else if (calibrate_cap) then
    write(*,'(a)') 'Copy these two values into props(13) and props(14) of your Hardening-Soil-MN-Bricks input.'
  else
    write(*,'(a)') 'Copy this value into props(12) of your Hardening-Soil-MN-Bricks input (alpha and Hpp as given).'
  end if

  deallocate(props)

end program calibrate_hs_bricks
