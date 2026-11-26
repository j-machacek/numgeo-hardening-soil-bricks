!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                          Copyright (C) 2026 Jan Machacek
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 01.06.2026
!
! DESCRIPTION:
!> Expose constitutive model implementations of numgeo to the Abaqus user subroutine UMAT.
!> The implementation is designed to be flexible and allows to easily add new constitutive
!> models. The wrapper forwards the standard UMAT arguments to the model. The optional property
!> props(17) selects the tangent operator returned to the driver (1 = elastic operator, default;
!> 2 = consistent tangent).
!
!> The following models are currently exposed:
!>* Hardening-Soil-MN-Bricks : Hardening Soil model with Matsuoka-Nakai yield surface and the
!>                              BRICK small-strain stiffness extension
!
!>### History
!>* 11.04.2026, J. Machacek - Initial version
!>* 01.06.2026, J. Machacek - Reworked for the standalone Hardening Soil release
!>* 02.07.2026, J. Machacek - Switched to the Hardening-Soil-MN-Bricks model (small-strain stiffness extension): nprops 14->16, nstatev 5->73, calls hardening_soil_MN_bricks / optimize_hs_bricks_internal_constants. Model identifier now matched with an exact string comparison instead of index(model,...)>0: a substring match is unsafe once another model name is a prefix of this one (as is the case here, 'Hardening-Soil-MN' is a prefix of 'Hardening-Soil-MN-Bricks').
!>* 10.11.2026, J. Machacek - Interface of the synchronised constitutive module: stop if the model requests a cutback (the driver cannot repeat an increment); optional props(17) = tangent operator (1 = elastic operator, default; 2 = consistent tangent)
!>* 15.11.2026, J. Machacek - Eiref = 0: Eiref determined at the first call (optimize_hs_bricks_initial_stiffness), together with alpha and Hpp if both are zero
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
  use material_hardening_soil_MN_bricks_, only: hardening_soil_MN_bricks, optimize_hs_bricks_internal_constants, &
                                                optimize_hs_bricks_initial_stiffness

  implicit none

  character*80 cmname

  integer :: ntens,nstatev,nprops,ndi,nshr,noel,npt,layer,kspt,kstep,kinc

  real(rk) :: sse,spd,scd,rpl,drpldt,dtime,temp,dtemp,pnewdt,celent

  real(rk) :: stress(ntens),statev(nstatev),ddsdde(ntens,ntens),ddsddt(ntens),drplde(ntens), &
              stran(ntens),dstran(ntens),time(2),predef(1),dpred(1), &
              props(nprops),coords(3),drot(3,3),dfgrd0(3,3),dfgrd1(3,3)

  ! For compatibility with numgeo
  character*50 :: model                     ! string for identifying the material model to be called

  integer(ik), parameter :: NPROPS_REQUIRED = 16    ! Hardening-Soil-MN-Bricks: props(15)=gamma07, props(16)=G0ref
  integer(ik), parameter :: NPROPS_OPTIONAL = 17    ! with the optional props(17) = tangent operator (1 or 2)
  integer(ik), parameter :: NSTATEV_REQUIRED = 73   ! statev(6)=Gm, statev(7)=n_bricks, statev(8:73)=brick strain history

  integer(ik) :: isp                         ! position of the first blank after the model name token
  integer(ik) :: tangent                     ! tangent operator: 1 = elastic operator (default), 2 = consistent tangent
  logical :: request_cutback                 ! the model found no admissible stress state for this strain increment
  logical :: calibrate_cap                   ! alpha and Hpp are both given as zero and determined here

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

  if (model == 'Hardening-Soil-MN-Bricks') then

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

    ! Note: props(12) = Eiref, props(13) = alpha and props(14) = Hpp are internal constants; given as zero,
    ! they are obtained once from the primary parameters, as numgeo does when it reads the material
    ! (see README, or use the standalone calibration tool in tools/calibrate_hs_bricks.f90):
    ! Eiref = 0: Eiref such that a simulated drained triaxial test reproduces E50ref
    ! (optimize_hs_bricks_initial_stiffness), together with alpha and Hpp if both are given as zero;
    ! Eiref > 0 and alpha = Hpp = 0: alpha and Hpp (optimize_hs_bricks_internal_constants).
    ! The scalar model time argument is unused by the model; time(1) (step time) is passed.

    ! should be executed only once at the very beginning of an analysis
    ! since Incremental driver is serial by nature, this is easily done here
    ! in Abaqus another approach will be required, e.g.
    ! 1) using statevs to store the parameters. Then the material model needs some modification.
    ! 2) using uexternaldb to interact with abaqus before the first call of the constitutive model
    calibrate_cap = props(13) <= 1e-6_rk .and. props(14) <= 1e-6_rk
    if ( props(12) <= 1e-6_rk ) then
      call optimize_hs_bricks_initial_stiffness(props, NPROPS_REQUIRED, calibrate_cap)
      if (calibrate_cap) then
        write(*,*) 'Hardening-Soil-MN-Bricks model determined internal constants using optimisation process: ' // &
                   'Eiref = ', props(12), ', alpha = ', props(13), ', Hpp = ', props(14), '.'
      else
        write(*,*) 'Hardening-Soil-MN-Bricks model determined internal constants using optimisation process: ' // &
                   'Eiref = ', props(12), '.'
      end if
    else if ( calibrate_cap ) then
      call optimize_hs_bricks_internal_constants(props, NPROPS_REQUIRED)
      write(*,*) 'Hardening-Soil-MN-Bricks model determined internal constants using optimisation process: ' // &
                 'alpha = ', props(13), ', Hpp = ', props(14), '.'
    end if

    ! The state of the first increment of the analysis is initialised by the model for kstep = 1 and kinc = 1.
    ! The zero-load call of the driver at the start of a step (kstep = 0, kinc = 0) only returns the stiffness.
    request_cutback = .false.
    call hardening_soil_MN_bricks(stress,statev,ddsdde,dstran,time(1),dtime,ntens,nstatev,props,nprops,kstep,kinc, &
                                  request_cutback,tangent)

    ! No admissible stress state was found for this strain increment: the model has left stress and state
    ! variables unchanged. The driver cannot repeat an increment with a smaller size.
    if (request_cutback) then
      write(*,*) 'Error: the Hardening-Soil-MN-Bricks model found no admissible stress state in step ', kstep, &
                 ', increment ', kinc, '. Reduce the size of the increments in test.inp.'
      stop
    end if

  else

    write(*,*) ' '
    write(*,*) 'Error: material model identifier not correct.'
    write(*,*) ' '
    write(*,*) 'choose one of the following models:'
    write(*,*) 'Hardening-Soil-MN-Bricks'
    stop

  end if

  return

end subroutine umat
