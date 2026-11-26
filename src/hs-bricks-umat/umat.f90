!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                          Copyright (C) 2026 Jan Machacek
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 01.06.2026
!
! DESCRIPTION:
!> Minimal Abaqus UMAT interface for the Hardening-Soil-MN-Bricks model, forming a small
!> standalone library together with precision_.f90, compatibility_numgeo_.f90 and
!> numgeo_hardening_soil_MN_bricks_.f90 (the standalone copy of the current numgeo constitutive
!> module and its compatibility layer, see README.md in this folder). No other file in this library depends on
!> anything outside these four files: it can be dropped into any UMAT-based build (Abaqus, or any
!> other host that calls a Fortran UMAT-convention subroutine) on its own, without the
!> incrementalDriver/tools/example infrastructure of the fuller numgeo-hardening-soil repository.
!>
!> This wrapper only exposes:
!>* Hardening-Soil-MN-Bricks : Hardening Soil model with Matsuoka-Nakai yield surface and the
!>                              BRICK small-strain stiffness extension
!
!>### History
!>* 11.04.2026, J. Machacek - Initial version (as part of the numgeo-hardening-soil repository)
!>* 01.06.2026, J. Machacek - Reworked for the standalone Hardening Soil release
!>* 02.07.2026, J. Machacek - Extracted into this minimal standalone UMAT library and switched to the Hardening-Soil-MN-Bricks model (small-strain stiffness extension): nprops 14->16, nstatev 5->73, calls hardening_soil_MN_bricks / optimize_hs_bricks_internal_constants. Model identifier now matched with an exact string comparison instead of index(model,...)>0: a substring match is unsafe once another model name is a prefix of this one (as is the case here, 'Hardening-Soil-MN' is a prefix of 'Hardening-Soil-MN-Bricks').
!>* 21.08.2026, J. Machacek - Reject unsupported stress-vector layouts before entering the model; use modern character declarations
!>* 10.11.2026, J. Machacek - Interface of the synchronised constitutive module: a cutback request of the model is passed to Abaqus through pnewdt; optional props(17) = tangent operator (1 = elastic operator, default; 2 = consistent tangent)
!>* 15.11.2026, J. Machacek - Stop with a message also if Eiref (props(12)) is zero: it is determined with the calibration tool, as alpha and Hpp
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
  
!
! Abaqus user subroutine for constitutive models
!

subroutine umat(stress,statev,ddsdde,sse,spd,scd,rpl,ddsddt,drplde,drpldt, &
                stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname,&
                ndi,nshr,ntens,nstatev,props,nprops,coords,drot,pnewdt,&
                celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,kstep,kinc)

  ! For compatibility with numgeo
  use precision_, only: rk, ik
  use material_hardening_soil_MN_bricks_, only: hardening_soil_MN_bricks, optimize_hs_bricks_internal_constants

  implicit none

  character(len=80) :: cmname

  integer :: ntens,nstatev,nprops,ndi,nshr,noel,npt,layer,kspt,kstep,kinc

  real(rk) :: sse,spd,scd,rpl,drpldt,dtime,temp,dtemp,pnewdt,celent

  real(rk) :: stress(ntens),statev(nstatev),ddsdde(ntens,ntens),ddsddt(ntens),drplde(ntens), &
              stran(ntens),dstran(ntens),time(2),predef(1),dpred(1), &
              props(nprops),coords(3),drot(3,3),dfgrd0(3,3),dfgrd1(3,3)

  ! For compatibility with numgeo
  character(len=80) :: model                     ! string for identifying the material model to be called

  integer(ik), parameter :: NPROPS_REQUIRED = 16    ! Hardening-Soil-MN-Bricks: props(15)=gamma07, props(16)=G0ref
  integer(ik), parameter :: NPROPS_OPTIONAL = 17    ! with the optional props(17) = tangent operator (1 or 2)
  integer(ik), parameter :: NSTATEV_REQUIRED = 73   ! statev(6)=Gm, statev(7)=n_bricks, statev(8:73)=brick strain history

  integer(ik) :: isp                         ! position of the first blank after the model name token
  integer(ik) :: tangent                     ! tangent operator: 1 = elastic operator (default), 2 = consistent tangent
  logical :: request_cutback                 ! the model found no admissible stress state for this strain increment

  !
  ! Evaluate material model identifier and call corresponding constitutive model routine
  !
  ! Note: an exact comparison of the first whitespace-delimited token (not a substring search
  ! over the full line) is used deliberately. The cmname line in parameters.inp customarily
  ! carries a trailing descriptive label (e.g. "Hardening-Soil-MN-Bricks     cmname"), so the raw
  ! line cannot be compared as-is; and 'Hardening-Soil-MN' is itself a prefix of
  ! 'Hardening-Soil-MN-Bricks', so index(model,'Hardening-Soil-MN') > 0 would also match this
  ! model's own name (and would silently swallow every Bricks request if the base model were
  ! ever reintroduced as a second, earlier-checked branch).

  model = adjustl(cmname)
  isp = index(trim(model)//' ', ' ')     ! first blank after the (left-justified) name token
  if (isp > 1) model = model(1:isp-1)

  if (model == 'HARDENING-SOIL-MN-BRICKS') then

    if (ndi /= 3 .or. (ntens /= 4 .and. ntens /= 6)) then
      write(*,*) 'Error: Hardening-Soil-MN-Bricks supports only NTENS=4 or NTENS=6 with NDI=3.'
      write(*,*) ' NDI = ', ndi, ', NSHR = ', nshr, ', NTENS = ', ntens
      stop
    end if

    !
    ! Hardening Soil model with Matsuoka-Nakai yield surface and BRICK small-strain stiffness
    !

    ! Documentation of the required properties for the Hardening Soil (MN, Bricks) model can be
    ! found in the online numgeo documentation:
    ! https://j-machacek.github.io/numgeo/

    if (nprops /= NPROPS_REQUIRED .and. nprops /= NPROPS_OPTIONAL) then
      write(*,*) 'Error: nprops not correct for Hardening-Soil-MN-Bricks model. required nprops = ', NPROPS_REQUIRED, &
                 ' (or ', NPROPS_OPTIONAL, ' with the optional props(17) = tangent operator)'
      stop
    end if

    if (nstatev /= NSTATEV_REQUIRED) then
      write(*,*) 'Error: nstatev not correct for Hardening-Soil-MN-Bricks model. required nstatev = ', NSTATEV_REQUIRED
      stop
    end if

    ! Optional property props(17): tangent operator returned in ddsdde. 1 (default, nprops = 16): elastic
    ! operator of the stress update; 2: consistent tangent (finite differences of the stress update,
    ! unsymmetric).
    tangent = 1_ik
    if (nprops == NPROPS_OPTIONAL) then
      tangent = nint(props(NPROPS_OPTIONAL), kind=ik)
      if (abs(props(NPROPS_OPTIONAL) - real(tangent, kind=rk)) > 1.0e-12_rk .or. &
          (tangent /= 1_ik .and. tangent /= 2_ik)) then
        write(*,*) 'Error: props(17) (tangent operator) of the Hardening-Soil-MN-Bricks model must be 1 or 2. ', &
                   'props(17) = ', props(NPROPS_OPTIONAL)
        stop
      end if
    end if

    ! Note: props(12) = Eiref, props(13) = alpha and props(14) = Hpp are internal constants; they are obtained
    ! once from the primary parameters using the routines optimize_hs_bricks_initial_stiffness and
    ! optimize_hs_bricks_internal_constants (see README). They are not determined here: this should be executed
    ! only once at the very beginning of an analysis, and Abaqus calls the UMAT for every integration point. In
    ! Abaqus another approach would be required, e.g.
    ! 1) using statevs to store the parameters. Then the material model needs some modification.
    ! 2) using uexternaldb to interact with abaqus before the first call of the constitutive model
    ! Use the standalone calibration tool (tools/calibrate_hs_bricks.f90) beforehand instead.
    ! The scalar model time argument is unused by the model; time(1) (step time) is passed.

    if ( props(12) <= 1e-6_rk .or. (props(13) <= 1e-6_rk .and. props(14) <= 1e-6_rk) ) then
      write(*,*) 'Error: the internal constants of the Hardening-Soil-MN-Bricks model are not given: Eiref ' // &
                 '(props(12)) is zero, or alpha (props(13)) and Hpp (props(14)) are both zero. Determine ' // &
                 'them beforehand with the executable numgeo-hs-bricks-calibration shipped with this code ' // &
                 'and pass them via the props array.'
      stop
    end if

    ! The state of the first increment of the analysis is initialised by the model for kstep = 1 and kinc = 1.
    request_cutback = .false.
    call hardening_soil_MN_bricks(stress,statev,ddsdde,dstran,time(1),dtime,ntens,nstatev, &
                                  props,nprops,kstep,kinc,request_cutback,tangent)

    ! No admissible stress state was found for this strain increment (return mapping and refined substeps
    ! failed): the model has left stress and state variables unchanged. Abaqus abandons the increment and
    ! repeats it with a quarter of the time increment.
    if (request_cutback) pnewdt = 0.25_rk

  else

    write(*,*) ' '
    write(*,*) 'Error: material model identifier not correct.'
    write(*,*) ' Model passed to umat: ' // model
    write(*,*) ' '
    write(*,*) 'choose one of the following models:'
    write(*,*) 'HARDENING-SOIL-MN-BRICKS'
    stop

  end if

  return

end subroutine umat
