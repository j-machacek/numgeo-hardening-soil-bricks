!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! MODULE: material_hardening_soil_MN_bricks_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 20.12.2025
!
! DESCRIPTION:
!
!> Hardening Soil model [1] with Matsuoka-Nakai failure surface [2] following the dissertation of Th. Benz
!> extended by the BRICK small-strain stiffness formulation (HS-Brick) of Cudny & Truty [5],
!> which is based on the nested strain-space yield surface concept of Simpson [6].
!
!> The current implementation builds upon the implementation by Leonardo José Cocco [4]
!> who kindly provided the original Fortran code in UMAT format, which was used as the basis for the implementation in numgeo.
!> The base subroutines of the BRICK extension (string properties and brick movement)
!> were kindly provided by M. Cudny and were refactored for the integration in numgeo.
!> The implementation and its standalone version numgeo-hardening-soil-bricks are published in [8].
!
!> For the integration in numgeo, the original code was refactored: 
!> ... Changed form to modern fortran, naming conventions, translated comments,
!> ... Parameters to derived type + type bound procedure 
!> ... Reduced LOC, improved readability
!> ... Added fucntions: yield_function_fs, get_elastic_jacobian, lode_shape_facators, get_mob_dilatancy_angle
!> ... Proper intent(..), minimal calling interfaces, remove LAPACK dependency
!> ... Cleaned return mapping subroutines, return cumulative elastic tangent
!> ... subincrement size depending on target strain
!> ... Speed-up compared to original version x5
!
!> HS-Brick extension (see [5]):
!> ... The hypoelastic kernel of the base model (stress-dependent Eur, constant nu) is replaced by a
!>     strain- and stress-dependent stiffness E_t = 2(1+nu)*Gref_t*fac, with Gur_ref <= Gref_t <= G0ref.
!>     The reference tangent shear modulus Gref_t is controlled by NBRICKS = 10 nested yield surfaces
!>     (bricks) in strain space, whose relative distances to the "man" (total strain) are measured by the
!>     shear strain invariant gamma = sqrt(3/2 e:e) of the strain distance (Box 1 in [5]).
!> ... The elastic predictor is sub-incremented such that the shear strain invariant of a single brick
!>     sub-increment does not exceed GAMMA_SUB_MAX = 5.0e-5 (Box 2 in [5]).
!> ... The hardening laws of the deviatoric and volumetric mechanisms are enhanced by the factor
!>     H_i = Gm**(1 + Eur_ref/(2 E50_ref)), where Gm is the minimum of Gref_t/Gur_ref over the loading
!>     history (Eqs. 22-24 in [5]). The moduli Ei and Eur entering the yield function fs remain the
!>     standard barotropic ones of the base model (Sect. 4.1 in [5]).
!> ... Additional material properties: props(15) = gamma07 (shear strain at a secant shear modulus of 0.700 G0),
!>     props(16) = G0ref (small-strain reference shear modulus at pref). For G0ref = Eur_ref/(2(1+nu))
!>     the extension degenerates to the base Hardening Soil model.
!> ... State variables (nstatev >= 73): statev(1) = void ratio (updated with the dilatancy cut-off E_MAX > 0 only),
!>     statev(2) = gammapss, statev(3) = pp,
!>     statev(4) = p, statev(5) = q, statev(6) = Gm, statev(7) = number of active bricks,
!>     statev(8:13) = man strain (tensorial shear components, order 11,22,33,12,13,23),
!>     statev(14:73) = brick strains (6 components per brick, same order and convention).
!
!> History
!>* 20.12.2025, J. Machacek - Initial version
!>* 27.12.2025, J. Machacek - Further refactoring and speed-up of derivatives (2-3x faster)
!>* 06.03.2026, J. Machacek - Control parameters now in derived type
!>* 09.03.2026, J. Machacek - Use the sines of the friction angles directly; control variables in a derived type; safeguards of the mobilised dilatancy angle; precomputed tensor operations (x2 faster)
!>* 01.06.2026, J. Machacek - Helper functions mob_sin_phi, yield_function_fc and stiffness_factor; precomputed material constants; trimmed interfaces; dead code removed; error stop on NaN
!>* 01.07.2026, J. Machacek - HS-Brick small-strain extension [5]: brick strings, hardening enhancement H_i, props(15:16) = gamma07, G0ref, state variables 6-73
!>* 20.07.2026, J. Machacek - Correct engineering-shear Voigt derivatives of cone and cap functions; preserve return mapping, substepping, public interfaces and state-variable history
!>* 21.08.2026, J. Machacek - Synchronise the standalone UMAT source with the current numgeo implementation; restore first-increment state initialisation for iinc == 1; use standard-conforming declaration order for dummy array bounds
!>* 24.08.2026, J. Machacek - Calibration: globalised Newton iteration in logarithmic parameters, optional CSV history
!>* 03.11.2026, J. Machacek - Robust stress integration (zero start stress, apex, admissibility, return onto the failure surface, substeps incl. brick state, cutback); optional consistent tangent; calibration continuous, reachable limits reported
!>* 04.11.2026, J. Machacek - Optional dilatancy cut-off (E_MAX) [7]; at most NSUB_MAX larger substeps, no cutback; Gref_t >= Gur_ref (round-off reset the brick state)
!>* 06.11.2026, J. Machacek - df_dg_cone: q and its Hessian from the deviatoric stress components (round-off)
!>* 09.11.2026, J. Machacek - Dilatancy cut-off also in the returns onto the failure surface and onto the cap corner
!>* 10.11.2026, J. Machacek - Continuous stress update: mobilised dilatancy angle continuous at phi_cs; failure surface as second surface of the cone; moduli of fs from the current stress; continuous substep partition, also below the failure surface; return mappings converged on the stress residual as well; first increment initialised from its start stress; consistent tangent: central differences at equal principal stresses
!>* 14.11.2026, J. Machacek - Eiref = 0: Eiref determined such that a simulated drained triaxial test reproduces E50ref (optimize_hs_bricks_initial_stiffness); the cap counts as violated from the tolerance of its return mapping (no rejected zero strain increment at the corner of failure surface and cap)
!>* 15.11.2026, J. Machacek - Standalone copy synchronised with numgeo (commit ce913ba)
!>* 18.11.2026, J. Machacek - Cap centred at the origin of the p-q plane as in [3], [5] and in PLAXIS (was shifted by c cot(phi) as in [1]): yield function and its derivatives, hardening modulus, initial preconsolidation stress, return onto the intersection of failure surface and cap; search for Eiref ended when the simulated E50 no longer increases with Eiref
!>* 19.11.2026, J. Machacek - Standalone copy synchronised with numgeo (commit 56e7bcf with the search for Eiref of 18.11.2026)
!>* 20.11.2026, J. Machacek - Reference [8]: SoftwareX paper on this implementation
!
!> References
!
! [1] Schanz, T., Vermeer, P. A., Bonnier, P. G., 1999.
!     "The Hardening Soil model: formulation and verification."
!     In: Beyond 2000 in Computational Geotechnics — 10 Years of PLAXIS International. Balkema, Rotterdam, pp. 281–296.
! 
! [2] Matsuoka, H., Nakai, T., 1974.
!     "Stress-deformation and strength characteristics of soil under three different principal stresses.*"
!     Proceedings of the Japan Society of Civil Engineers 232, 59–70.
!
! [3] Benz, Thomas. 
!     „Small-Strain Stiffness of Soils and Its Numerical Consequences“. 
!     Dissertation, Inst. für Geotechnik, 2007. https://www.igs.uni-stuttgart.de/dokumente/Mitteilungen/55_Benz.pdf.
!
! [4] Cocco, L. J., und M. E. Ruiz. 
!     „Numerical Implementation of Hardening Soil Model“. 
!     In Numerical Methods in Geotechnical Engineering IX, Volume 1, 1. Aufl., von Manuel De Matos Fernandes. 
!     CRC Press, 2018. https://doi.org/10.1201/9780429446931-25.
!
! [5] Cudny, M., und A. Truty. 
!     „Refinement of the Hardening Soil model within the small strain range“. 
!     Acta Geotechnica 15 (2020) 2031–2051. https://doi.org/10.1007/s11440-020-00945-5.
!
! [6] Simpson, B., 1992.
!     "Retaining structures: displacement and design, 32nd Rankine Lecture."
!     Géotechnique 42(4), 541–576.
!
! [7] PLAXIS 2019, Material Models Manual, Chap. 6 (Hardening Soil model), pp. 78-79: dilatancy cut-off,
!     Eqs. (6.20) and (6.21).
!
! [8] Machacek, J., Cocco, L. J., Cudny, M., 2026.
!     "Numgeo-hardening-soil-bricks: an open Fortran implementation of the Hardening Soil model with Matsuoka-Nakai
!     failure and BRICK small-strain stiffness."
!     SoftwareX 36, 103075. https://doi.org/10.1016/j.softx.2026.103075.
!
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
module material_hardening_soil_MN_bricks_
  use precision_, only: rk, ik
  use compatibility_numgeo_, only: pi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  
  private
  public:: hardening_soil_MN_bricks, optimize_hs_bricks_internal_constants, optimize_hs_bricks_initial_stiffness
  
  ! BRICK small-strain extension constants (added 01.07.2026, J. Machacek)
  integer(ik), parameter :: NBRICKS = 10                       ! number of bricks (nested yield surfaces in strain space)
  real(rk), parameter :: GAMMA_SUB_MAX = 5.0e-5_rk             ! max. shear strain invariant per brick sub-increment (Box 2 in [5])
  integer(ik), parameter :: NSTATEV_BRICKS = 13 + 6*NBRICKS    ! required number of state variables (= 73)
  
  type material_properties_ty_
    real(rk) :: E50
    real(rk) :: Eoed
    real(rk) :: Eur
    real(rk) :: m
    real(rk) :: c
    real(rk) :: phi
    real(rk) :: psi
    real(rk) :: nu
    real(rk) :: pref
    real(rk) :: K0nc
    real(rk) :: Rf
    real(rk) :: Ei
    real(rk) :: alpha
    real(rk) :: Hpp
    ! internal parameter
    real(rk) :: Ks
    real(rk) :: Kc
    real(rk) :: phi_mob_lim
    real(rk) :: ctan_phi
    real(rk) :: sin_phi
    real(rk) :: sin_psi
    real(rk) :: Mc
    real(rk) :: apex
    ! Precomputed constants
    real(rk) :: sin_phi_cs      ! critical-state friction (sine): (sin_phi-sin_psi)/(1-sin_phi*sin_psi)
    real(rk) :: eta_phi         ! (1-sin_phi)/sin_phi
    real(rk) :: Rf_eta_phi      ! Rf*(1-sin_phi)/sin_phi
    real(rk) :: inv_pref_apex   ! 1/(pref+apex)
    ! dilatancy cut-off (optional parameter E_MAX): the void ratio at the start of the increment has reached
    ! e_max, the mobilised dilatancy angle is zero (added 04.11.2026, J. Machacek)
    logical :: dilatancy_cutoff = .false.
    ! BRICK small-strain extension
    real(rk) :: gamma07         ! shear strain at a secant shear modulus of 0.700 G0, props(15)
    real(rk) :: G0              ! small-strain reference shear modulus at pref, props(16)
    real(rk) :: Gur_ref         ! reference unloading-reloading shear modulus: Eur_ref/(2(1+nu))
    real(rk) :: E0fac           ! 2(1+nu): converts a shear modulus into a Young's modulus (constant nu)
    real(rk) :: Gm_max          ! upper bound of the stiffness ratio Gm: G0/Gur_ref
    real(rk) :: exp_hi          ! exponent of the hardening enhancement H_i: 1 + Eur_ref/(2 E50_ref)
    real(rk) :: sl(NBRICKS)     ! string lengths of the bricks (shear strain invariant)
    real(rk) :: snbp(NBRICKS)   ! stiffness proportions of the bricks (delta omega in [5])
  contains
    procedure, pass(self) :: collect => material_collect_properties
  end type material_properties_ty_
      
  type controls_ty_
    real(rk) :: TOL = 1.0e-9_rk
    real(rk) :: TOL_phi = 1.0e-15_rk
    real(rk) :: STRESS_MIN = 0.1_rk
    real(rk) :: PHI_MOB_MAX = 0.999999_rk
    real(rk) :: PHI_MOB_MIN = 0.000001_rk
    integer(ik) :: MAXITER = 60       ! max. number of Newton iterations of a return mapping
    integer(ik) :: MAX_REFINE = 3     ! max. number of substep refinements after a failed return mapping
    integer(ik) :: SUB_REFINE = 4     ! factor by which the substep size is reduced per refinement
    integer(ik) :: NSUB_MAX = 10000   ! max. number of regular substeps below and of those beyond the failure
                                      ! surface, larger increments use larger substeps
    real(rk) :: SUBSTEP_STRAIN_PRE = 4.0e-5_rk ! strain (norm) of a regular substep below the failure surface. Its
                                               ! shear strain invariant (at most sqrt(3/2) times the norm) stays
                                               ! below GAMMA_SUB_MAX: one brick sub-increment per substep
    real(rk) :: SUBSTEP_STRAIN = 5.0e-6_rk ! strain (norm) of a regular substep beyond the failure surface
    real(rk) :: TOL_YIELD = 1.0e-12_rk   ! yield function relative to its terms below which, together with
                                        ! TOL_RESIDUAL, the Newton iteration of a return mapping is converged
    real(rk) :: TOL_FS_MIN = 2.0e-15_rk  ! lower bound of this tolerance of the shear yield function
    real(rk) :: TOL_RESIDUAL = 1.0e-11_rk ! stress residual of the backward-Euler return relative to the trial
                                         ! stress below which the Newton iteration of a return mapping is converged
    real(rk) :: TOL_ROUNDOFF = 1.0e-8_rk ! yield function relative to its terms below which a stagnating Newton
                                        ! iteration counts as converged (round-off)
    real(rk) :: TOL_REDUCTION = 1.0e-3_rk ! reduction of the yield function with respect to the trial state from which
                                         ! a stagnating Newton iteration counts as converged
    real(rk) :: TOL_FAILURE = 1.0e-3_rk  ! relative exceedance of the Matsuoka-Nakai failure criterion (sin(phi_mob))
                                        ! above which a stress state is inadmissible
    real(rk) :: PERTURBATION = 1.0e-8_rk ! strain perturbation of the finite differences of the consistent tangent
    real(rk) :: TOL_TIE = 1.0e-6_rk      ! difference of the two largest principal stresses relative to the stress
                                        ! below which they count as equal (central differences of the tangent)
    real(rk) :: TANGENT_MAX_RATIO = 10.0_rk ! largest ratio of the entries of the consistent to those of the elastic
                                           ! tangent; larger entries indicate a jump of the stress update
  end type controls_ty_

  ! Hardening factor: dgammapss = dl * H_GAMMA, with H_GAMMA = 3/2
  real(rk), parameter :: H_GAMMA = 1.5_rk

  contains

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2026
  !
  !> Main driver of the Hardening Soil model with Matsuoka-Nakai yield surface and BRICK small-strain
  !> extension (HS-Brick, [5]): stress update of the increment (integrate_increment) and tangent operator.
  !> The tangent is the elastic operator of the stress update, evaluated with the small-strain stiffness E_t at
  !> the end of the increment (tangent = 1 or absent), or the consistent tangent (tangent = 2), i.e. the
  !> derivative of the stress update with respect to the strain increment (numerical_tangent). The consistent
  !> tangent is evaluated for increments with a return mapping or with substepping (numerical_tangent). For
  !> elastic increments it is the elastic operator with the mean modulus of the sub-increments of the brick
  !> predictor, the derivative of the elastic stress update (the modulus is piecewise constant in the strain).
  !
  !>### History
  !>* 03.11.2026, J. Machacek - Initial version: driver of integrate_increment, optional consistent tangent
  !>* 04.11.2026, J. Machacek - Optional argument e_max (dilatancy cut-off)
  !>* 10.11.2026, J. Machacek - Flag plastic of integrate_increment instead of the integration path
  !
  subroutine hardening_soil_MN_bricks(stress,statev,dds_dde,dstrain,time,dtime,ntens,nstatev,props,nprops,istep,iinc, &
                                      request_cutback,tangent,e_max)
    implicit none

    integer, intent(in) :: ntens
    integer, intent(in) :: nstatev
    integer, intent(in) :: nprops
    integer, intent(in) :: istep
    integer, intent(in) :: iinc
    real(rk), dimension(ntens), intent(inout) :: stress
    real(rk), dimension(nstatev), intent(inout) :: statev
    real(rk), dimension(ntens,ntens), intent(inout) :: dds_dde
    real(rk), dimension(ntens), intent(in) :: dstrain
    real(rk), dimension(nprops), intent(in) :: props
    real(rk), intent(in) :: time
    real(rk), intent(in) :: dtime
    logical, intent(inout) :: request_cutback
    integer(ik), intent(in), optional :: tangent   ! tangent operator: 1 = elastic (default), 2 = consistent
    real(rk), intent(in), optional :: e_max        ! dilatancy cut-off: maximum void ratio (0 or absent: none)

    real(rk) :: stress0(ntens), statev0(nstatev)
    logical :: plastic
    real(rk) :: e_max_, E_mean
    type(material_properties_ty_) :: mat

    e_max_ = 0.0_rk
    if (present(e_max)) e_max_ = e_max

    ! state at the start of the increment (incl. the brick state)
    stress0 = stress
    statev0 = statev

    call integrate_increment(stress,statev,dds_dde,dstrain,time,dtime,ntens,nstatev,props,nprops,istep,iinc, &
                             request_cutback,plastic,E_mean,e_max_)
    if (request_cutback) return

    if (.not. present(tangent)) return

    if (tangent == 2 .and. plastic) then
      call numerical_tangent(stress0,statev0,stress,dstrain,time,dtime,ntens,nstatev,props,nprops,istep,iinc, &
                             dds_dde,e_max_)
    else if (tangent == 2 .and. E_mean > 0.0_rk) then
      ! elastic increment: the stress of the brick predictor is the sum of the sub-increments with piecewise
      ! constant moduli; its derivative is the elastic operator with their mean modulus
      call mat%collect(props,nprops)
      dds_dde = get_elastic_jacobian(E_mean,mat%nu,ntens)
    end if

  end subroutine hardening_soil_MN_bricks


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2026
  !
  !> Consistent (algorithmic) tangent of the stress update: derivative of the stress at the end of the increment
  !> with respect to the strain increment by finite differences with h = ctrl%PERTURBATION, in the Voigt
  !> convention of dds_dde (engineering shear strains). Forward differences,
  !>   dds_dde(:,j) = (stress(dstrain + h e_j) - stress(dstrain)) / h,
  !> or, if the two largest principal stresses at the end of the increment are equal, central differences,
  !>   dds_dde(:,j) = (stress(dstrain + h e_j) - stress(dstrain - h e_j)) / (2 h):
  !> the minor compressive principal stress of the stress-dependent moduli has a kink there and the one-sided
  !> derivatives differ. Each perturbed stress update starts from the state at the start of the increment (incl.
  !> the brick state). The derivative thus contains the strain dependence of the small-strain stiffness, the
  !> stress dependence of the moduli, of the Lode-angle factor chi and of the flow rule, and the hardening within
  !> the substeps. The tangent is generally unsymmetric (non-associated flow of the cone).
  !> dds_dde is left unchanged (elastic operator) if the stress lies at the apex (the stress update does not depend
  !> on the strain increment there), if a perturbed stress update requests a cutback, if the result is not finite,
  !> or if an entry exceeds ctrl%TANGENT_MAX_RATIO times the largest entry of the elastic operator (a jump of the
  !> stress update within the perturbation).
  !
  !>### History
  !>* 03.11.2026, J. Machacek - Initial version
  !>* 04.11.2026, J. Machacek - Argument e_max (dilatancy cut-off)
  !>* 10.11.2026, J. Machacek - Central differences at equal principal stresses; no imposed integration path
  !
  subroutine numerical_tangent(stress0, statev0, stress, dstrain, time, dtime, ntens, nstatev, props, nprops, &
                               istep, iinc, dds_dde, e_max)
    use compatibility_numgeo_, only: roscoe_pq_voigt, cartesian_to_principal_stress_analytical
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer, intent(in) :: ntens
    integer, intent(in) :: nstatev
    integer, intent(in) :: nprops
    integer, intent(in) :: istep
    integer, intent(in) :: iinc
    real(rk), intent(in) :: stress0(ntens)              ! stress at the start of the increment
    real(rk), intent(in) :: statev0(nstatev)            ! state variables at the start of the increment
    real(rk), intent(in) :: stress(ntens)               ! stress at the end of the increment
    real(rk), intent(in) :: dstrain(ntens)
    real(rk), intent(in) :: props(nprops)
    real(rk), intent(in) :: time
    real(rk), intent(in) :: dtime
    real(rk), intent(in) :: e_max                       ! dilatancy cut-off: maximum void ratio (0: none)
    real(rk), intent(inout) :: dds_dde(ntens,ntens)

    type(material_properties_ty_) :: mat
    type(controls_ty_) :: ctrl
    real(rk) :: D(ntens,ntens), dds_dde_pert(ntens,ntens)
    real(rk) :: stress_pert(ntens), stress_back(ntens), statev_pert(nstatev), dstrain_pert(ntens)
    real(rk) :: p, q, tol_roundoff, S(3), gap
    real(rk) :: E_mean_pert
    logical :: cutback_pert, plastic_pert, central
    integer(ik) :: j

    call mat%collect(props,nprops)

    ! apex (round-off as in stress_state_admissible): the elastic operator is kept
    call roscoe_pq_voigt(ntens, stress, p, q)
    tol_roundoff = 1.0e-12_rk*max(abs(p), mat%apex, ctrl%STRESS_MIN)
    if (q <= tol_roundoff .and. p + mat%apex <= tol_roundoff) return

    ! central differences if the two largest principal stresses at the end of the increment are equal, within
    ! ctrl%TOL_TIE and the stress change of a perturbation
    S = cartesian_to_principal_stress_analytical(ntens,stress)
    gap = 2.0_rk*maxval(S) + minval(S) - (S(1) + S(2) + S(3))
    central = gap <= ctrl%TOL_TIE*max(maxval(abs(S)), ctrl%STRESS_MIN) + &
                     10.0_rk*maxval(abs(dds_dde))*ctrl%PERTURBATION

    do j = 1, ntens

      dstrain_pert = dstrain
      dstrain_pert(j) = dstrain_pert(j) + ctrl%PERTURBATION

      stress_pert = stress0
      statev_pert = statev0
      dds_dde_pert = dds_dde
      cutback_pert = .false.

      call integrate_increment(stress_pert,statev_pert,dds_dde_pert,dstrain_pert,time,dtime,ntens,nstatev,props, &
                               nprops,istep,iinc,cutback_pert,plastic_pert,E_mean_pert,e_max)

      if (cutback_pert) return

      if (central) then

        dstrain_pert = dstrain
        dstrain_pert(j) = dstrain_pert(j) - ctrl%PERTURBATION

        stress_back = stress0
        statev_pert = statev0
        dds_dde_pert = dds_dde
        cutback_pert = .false.

        call integrate_increment(stress_back,statev_pert,dds_dde_pert,dstrain_pert,time,dtime,ntens,nstatev,props, &
                                 nprops,istep,iinc,cutback_pert,plastic_pert,E_mean_pert,e_max)

        if (cutback_pert) return

        D(:,j) = (stress_pert - stress_back) / (2.0_rk*ctrl%PERTURBATION)

      else

        D(:,j) = (stress_pert - stress) / ctrl%PERTURBATION

      end if

    end do

    ! not finite, or entries far above those of the elastic operator: a jump of the stress update within the
    ! perturbation (e.g. a changed branch of the return mapping), no derivative
    if (.not. all(ieee_is_finite(D))) return
    if (maxval(abs(D)) > ctrl%TANGENT_MAX_RATIO*maxval(abs(dds_dde))) return

    dds_dde = D

  end subroutine numerical_tangent


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 20.12.2025
  !
  !> Stress update of the Hardening Soil model with Matsuoka-Nakai yield surface and BRICK small-strain
  !> extension (HS-Brick, [5]): elastic predictor with strain-dependent stiffness degradation,
  !> plastic corrector (plastic_corrector: cone / cap / both, with the failure surface as second surface of the
  !> cone) and state update.
  !> An increment which is larger than ctrl%SUBSTEP_STRAIN_PRE or whose trial stress lies beyond the failure
  !> surface is integrated with substeps: up to the point where the elastic trial stress reaches the failure
  !> surface (failure_fraction; the end of the increment if it does not) substeps of ctrl%SUBSTEP_STRAIN_PRE and
  !> the remainder, from there substeps of ctrl%SUBSTEP_STRAIN and the remainder (next_substep). This partition
  !> depends continuously on the strain increment. A part which would require more than ctrl%NSUB_MAX regular
  !> substeps is integrated with ctrl%NSUB_MAX larger ones.
  !> If the return mapping of a single-step increment does not converge or ends in an inadmissible state (not
  !> finite, tension beyond the apex, beyond the Matsuoka-Nakai failure surface), the whole increment is
  !> integrated with substeps of ctrl%SUBSTEP_STRAIN. A substep whose trial stress lies beyond the failure
  !> surface and whose return mapping fails is returned onto the failure surface (perfectly plastic, constant
  !> hardening variables). Other failed substeps are repeated, together with the remaining ones, with a substep
  !> size reduced by ctrl%SUB_REFINE (at most ctrl%MAX_REFINE times). If no admissible state is found, stress and
  !> state variables are left unchanged and a cutback is requested.
  !> In the first increment of step 1 the hardening variables are initialised from the stress at the start of
  !> the increment (initial_hardening).
  !> plastic is returned as true for increments with a return mapping or with substepping.
  !
  !>### History
  !>* 20.12.2025, J. Machacek - Initial version
  !>* 01.06.2026, J. Machacek - Use helpers and precomputed material constants; dead code removed; error stop on NaN; state initialised on the first increment only
  !>* 01.07.2026, J. Machacek - HS-Brick extension: brick state, sub-incremented elastic predictor with E_t, hardening enhancement H_i for cone and cap
  !>* 03.07.2026, J. Machacek - Initialise pp0 and gammapss0 only if pp0 is not set (statev(3) <= 0)
  !>* 03.11.2026, J. Machacek - Renamed from hardening_soil_MN_bricks; zero start stress, apex, checked return mappings, return onto the failure surface, refined substeps incl. brick state, cutback request; integration path recorded
  !>* 04.11.2026, J. Machacek - Dilatancy cut-off (void ratio in statev(1)); at most NSUB_MAX larger substeps
  !>* 10.11.2026, J. Machacek - Plastic corrector with the failure surface as second surface (plastic_corrector); continuous substep partition, substeps below the failure surface as well; first increment initialised from its start stress; flag plastic instead of the integration path
  !>* 14.11.2026, J. Machacek - Return onto the failure surface after a failed return mapping: threshold of the cap as in plastic_corrector
  !>* 18.11.2026, J. Machacek - Cap centred at the origin: hardening modulus hc with the mean stress instead of its distance to the apex
  !

  subroutine integrate_increment(stress,statev,dds_dde,dstrain,time,dtime,ntens,nstatev,props,nprops,istep,iinc, &
                                 request_cutback,plastic,E_mean,e_max)
    use compatibility_numgeo_, only: cartesian_to_principal_stress_analytical, roscoe_pq_voigt, invariant_J2, invariants_J2_J3
    implicit none
    
    integer, intent(in) :: ntens
    integer, intent(in) :: nstatev
    integer, intent(in) :: nprops
    integer, intent(in) :: istep
    integer, intent(in) :: iinc
    real(rk), dimension(ntens), intent(inout) :: stress
    real(rk), dimension(nstatev), intent(inout) :: statev
    real(rk), dimension(ntens,ntens), intent(inout) :: dds_dde
    real(rk), dimension(ntens), intent(in) :: dstrain
    real(rk), dimension(nprops), intent(in) :: props
    real(rk), intent(in) :: time
    real(rk), intent(in) :: dtime
    logical, intent(inout) :: request_cutback
    logical, intent(out) :: plastic   ! return mapping or substepping in the increment
    real(rk), intent(out) :: E_mean   ! mean Young's modulus of the brick predictor of a single-step increment (its
                                      ! derivative is the elastic operator with E_mean), 0 if not applicable
    real(rk), intent(in) :: e_max   ! dilatancy cut-off: maximum void ratio (0: none); void ratio in statev(1)

    real(rk) :: tanbeta, dstrain_sub(ntens)
                
    ! stiffness and hardening variables
    real(rk) :: hc, Mcs, chi
                
    ! stress and stress invariants
    real(rk) :: stress0(ntens), stress_par(ntens), S(3), sigma3, J2, J3, p, q, p0, q0
      
    ! trial state
    real(rk) :: stress_trial(ntens), p_trial, q_trial, fs_trial, fc_trial, sin_phi_mob_trial, sin_psi_mob_trial
    
    integer(ik) :: flag, irefine, nrefine

    ! substep partition in fractions of the strain increment: end of the part below the failure surface, sizes of
    ! the regular substeps below and beyond it, completed fraction, size and end of the current substep
    real(rk) :: alpha, size_pre, size_sub, t, dt_sub, t_end
    
    type(material_properties_ty_) :: mat
    type(controls_ty_) :: ctrl
    
    real(rk) :: gammapss0, gammapss, pp, pp0, fac
    real(rk) :: gammapss_start, pp_start   ! hardening variables at the start of the substepping
    real(rk) :: stress_sub0(ntens), gammapss_sub0, pp_sub0   ! state at the start of a substep

    ! BRICK small-strain state
    real(rk) :: Gm0, Gm       ! stiffness ratio Gm = min(Gref_t/Gur_ref) over the loading history (>= 1)
    real(rk) :: Gref_t        ! actual reference tangent shear modulus, Gur_ref <= Gref_t <= G0
    real(rk) :: E_t           ! actual Young's modulus of the elastic operator: 2(1+nu)*Gref_t*fac
    real(rk) :: H_i           ! hardening enhancement factor H_i = Gm**exp_hi (Eq. 24 in [5])
    real(rk) :: sn0(6), sn(6)                     ! man strain (tensorial shear components)
    real(rk) :: snb0(6,NBRICKS), snb(6,NBRICKS)   ! brick strains (tensorial shear components)
    integer(ik) :: n_bricks                       ! number of active (dragged) bricks
    real(rk) :: Gm_sub0, sn_sub0(6), snb_sub0(6,NBRICKS)   ! brick state at the start of a substep

    ! convergence of the return mappings and admissibility of the stress state
    logical :: substepping_required, converged

    ! stress state at the start of the increment
    stress0 = stress
    
    ! read in the material constants
    call mat%collect(props,nprops)
    
    ! dilatancy cut-off [7]: the void ratio at the start of the increment (statev(1)) has reached e_max
    mat%dilatancy_cutoff = e_max > 0.0_rk .and. statev(1) >= e_max
    
    gammapss0 = statev(2)
    pp0 = statev(3)

    ! read (or initialise) the BRICK small-strain state and create working copies
    call read_brick_state(statev, nstatev, mat, istep, iinc, Gm0, sn0, snb0)
    Gm = Gm0 ; sn = sn0 ; snb = snb0

    ! Stress-dependent stiffness factor at the beginning of the increment
    S = cartesian_to_principal_stress_analytical(ntens,stress)
    sigma3 = maxval((/-maxval(S),ctrl%STRESS_MIN/))
    fac = stiffness_factor(sigma3, mat)

    !
    ! Elastic predictor: trial stress at the end of the increment
    ! (BRICK stiffness degradation, sub-incremented following Box 2 in [5])
    !
    
    call brick_elastic_predictor(stress,dstrain,ntens,mat,fac,sn,snb,Gm,Gref_t,E_t,n_bricks,E_mean)
    
    dds_dde = get_elastic_jacobian(E_t,mat%nu,ntens)
    
    ! Determination of invariants and stresses to evaluate the yield function
    call roscoe_pq_voigt(ntens,stress,p_trial,q_trial)
    call invariants_J2_J3(stress,ntens,J2,J3)

    ! Lode angle-dependent formulation for the Matsuoka-Nakai criterion
    call lode_shape_factor(J2, J3, mat%sin_phi, chi)
            
    ! Parameter update with the stress state at the start of the increment
    ! (for zero stress the trial stress is used; the integration nevertheless starts from stress0)
    stress_par = stress0
    call roscoe_pq_voigt(ntens,stress_par,p0,q0)
    J2 = invariant_J2(stress_par,ntens)
    
    if (p0 == 0.0_rk .and. q0 == 0.0_rk) then
      stress_par = stress
      call roscoe_pq_voigt(ntens,stress_par,p0,q0)
      J2 = invariant_J2(stress_par,ntens)
    end if
    
    S = cartesian_to_principal_stress_analytical(ntens,stress_par)

    ! mobilised friciton angle, clamped to an upper and lower bound
    sin_phi_mob_trial = mob_sin_phi(p_trial, q_trial, chi, mat%apex)
    if (dabs(sin_phi_mob_trial) >= 1.0_rk) then
      sin_phi_mob_trial = ctrl%PHI_MOB_MAX
    else if (sin_phi_mob_trial > -1.0_rk .and. sin_phi_mob_trial <= 0.0_rk) then
      sin_phi_mob_trial = ctrl%PHI_MOB_MIN
    end if

    ! substepping if phi_mob_trial is greater than mat%phi or if the increment is larger than a regular substep
    ! below the failure surface. alpha: fraction of the increment at which the elastic trial stress reaches the
    ! failure surface (1 if it does not)
    alpha = 1.0_rk
    if (sin_phi_mob_trial > mat%sin_phi) alpha = failure_fraction(stress0, dstrain, ntens, mat, fac, Gm0, sn0, snb0)
    substepping_required = sin_phi_mob_trial > mat%sin_phi .or. norm2(dstrain) > ctrl%SUBSTEP_STRAIN_PRE

    plastic = .false.

    ! Hardening variables of the first increment of step 1: cone and cap through the stress at the start of the
    ! increment (through the trial stress for a zero start stress); pp0 only if it is not set (statev(3) <= 0)
    if (istep == 1 .and. iinc == 1) call initial_hardening(stress_par, ntens, mat, gammapss0, pp0)

    gammapss_start = gammapss0
    pp_start = pp0

    !
    ! mob. friction angle < mat. friction angle and increment not larger than a regular substep (no substepping
    ! required)
    !
    
    if (.not. substepping_required) then

       sigma3 = maxval([-maxval(S),ctrl%STRESS_MIN])
       fac = stiffness_factor(sigma3, mat)
       Mcs = chi*mat%Mc

       ! Hardening enhancement of the deviatoric and volumetric mechanisms (Eqs. 22-24 in [5])
       H_i = Gm**mat%exp_hi
       ! (mean stress limited by STRESS_MIN as for the stiffness: no vanishing or negative cap hardening)
       hc = 2.0_rk*mat%Hpp * fac * max(p0, ctrl%STRESS_MIN) * H_i

       ! mobilised dilatancy angle
       sin_psi_mob_trial = get_mob_dilatancy_angle(sin_phi_mob_trial, mat%sin_phi_cs, mat%apex, Mcs, p_trial, q_trial, &
                             mat%dilatancy_cutoff)

       ! Assessment of yield functions
       fs_trial = cone_yield_function(stress, ntens, mat, q_trial, sin_phi_mob_trial, gammapss0)
       fc_trial = yield_function_fc(p_trial, q_trial, pp0, chi, mat%alpha)

       ! Strategy for return to yield strength and stress calculation

       stress_trial = stress

       if (sin_psi_mob_trial >= mat%sin_psi) then
         tanbeta = 6.0_rk*mat%sin_psi/(3.0_rk-mat%sin_psi)
       else
         tanbeta = 6.0_rk*sin_psi_mob_trial/(3.0_rk-sin_psi_mob_trial)
       end if

       ! Verification of the Vertex (incl. trial states in tension beyond the apex)

       if (p_trial <= -0.97_rk*(q_trial*tanbeta+mat%apex) .or. p_trial + mat%apex <= 0.0_rk) then

         gammapss = gammapss0
         pp = pp0

         call enforce_vertex(p_trial,q_trial,stress,mat%apex,ntens)
         E_mean = 0.0_rk

         call commit_brick_state(statev,nstatev,Gm,n_bricks,sn,snb)
         statev(2) = gammapss
         statev(3) = pp
         statev(4) = p_trial
         statev(5) = q_trial
         if (e_max > 0.0_rk) statev(1) = (1.0_rk + statev(1))*exp(dstrain(1) + dstrain(2) + dstrain(3)) - 1.0_rk
         return

       end if

       ! Plastic corrector (elastic if no surface is violated)
       call plastic_corrector(stress_trial, ntens, mat, hc, H_i, dds_dde, chi, Mcs, gammapss0, pp0, p_trial, q_trial, &
                              sin_phi_mob_trial, sin_psi_mob_trial, fs_trial, fc_trial, stress, gammapss, pp, p, q, &
                              plastic, converged)

       ! failed return mapping: integrate the whole increment with regular substeps of ctrl%SUBSTEP_STRAIN instead
       if (.not. converged) then
         substepping_required = .true.
         alpha = 0.0_rk
       end if

    end if

    !
    ! substepping if phi_mob_trial is greater than mat%phi, if the increment is larger than a regular substep or
    ! if the return mapping above failed
    !

    if (substepping_required) then
      
      stress = stress0
      gammapss0 = gammapss_start
      pp0 = pp_start
      
      ! discard the whole-increment brick trial update; the bricks are re-driven per sub-increment
      Gm = Gm0 ; sn = sn0 ; snb = snb0

      ! Partition of the increment in fractions of dstrain: up to alpha regular substeps of
      ! ctrl%SUBSTEP_STRAIN_PRE and the remainder, then regular substeps of ctrl%SUBSTEP_STRAIN and the remainder
      ! (larger ones if more than ctrl%NSUB_MAX were needed). The partition depends continuously on dstrain, and
      ! a substep of zero size leaves the state unchanged.
      size_pre = max(ctrl%SUBSTEP_STRAIN_PRE/max(norm2(dstrain), tiny(1.0_rk)), &
                     alpha/real(ctrl%NSUB_MAX, kind=rk))
      size_sub = max(ctrl%SUBSTEP_STRAIN/max(norm2(dstrain), tiny(1.0_rk)), &
                     (1.0_rk - alpha)/real(ctrl%NSUB_MAX, kind=rk))
      plastic = .true.

      t = 0.0_rk
      irefine = 0
      nrefine = 1

      substepping: do

         flag = 0
         converged = .true.

         ! size of the substep and completed fraction of the increment at its end
         call next_substep(t, alpha, size_pre, size_sub, nrefine, dt_sub, t_end)
         dstrain_sub = dt_sub*dstrain

         ! state at the start of the substep (restored if the substep has to be refined)
         stress_sub0 = stress
         gammapss_sub0 = gammapss0
         pp_sub0 = pp0
         Gm_sub0 = Gm ; sn_sub0 = sn ; snb_sub0 = snb
      
         S = cartesian_to_principal_stress_analytical(ntens,stress)
         sigma3 = maxval((/-maxval(S),ctrl%STRESS_MIN/))
         p0 = -(stress(1)+stress(2)+stress(3))/3.0_rk
         
         fac = stiffness_factor(sigma3, mat)
         
         ! Calculation of the test stress at the end of the sub-increment
         ! (BRICK stiffness degradation; at most one internal brick sub-increment for the small dstrain_sub)
         call brick_elastic_predictor(stress,dstrain_sub,ntens,mat,fac,sn,snb,Gm,Gref_t,E_t,n_bricks)
         
         dds_dde = get_elastic_jacobian(E_t,mat%nu,ntens)
         
         ! Hardening enhancement of the deviatoric and volumetric mechanisms (Eqs. 22-24 in [5])
         H_i = Gm**mat%exp_hi
         hc  = 2.0_rk*mat%Hpp * fac * max(p0, ctrl%STRESS_MIN) * H_i
      
         ! Determination of invariants and stresses to evaluate the creep function
         call roscoe_pq_voigt(ntens,stress,p_trial,q_trial)
         call invariants_J2_J3(stress,ntens,J2,J3)
      
         ! Lode angle-dependent formulation for the Matsuoka-Nakai criterion
         call lode_shape_factor(J2, J3, mat%sin_phi, chi)
         Mcs = chi*mat%Mc

         ! mobilised friciton angle, clamped to an upper and lower bound
         sin_phi_mob_trial = mob_sin_phi(p_trial, q_trial, chi, mat%apex)
         if (dabs(sin_phi_mob_trial) >= 1.0_rk) then
           sin_phi_mob_trial = ctrl%PHI_MOB_MAX
         else if (sin_phi_mob_trial > -1.0_rk .and. sin_phi_mob_trial <= 0.0_rk) then
           sin_phi_mob_trial = ctrl%PHI_MOB_MIN
         end if
            
         ! mobilised friciton angle and dilatancy angle
         sin_psi_mob_trial = get_mob_dilatancy_angle(sin_phi_mob_trial, mat%sin_phi_cs, mat%apex, Mcs, p_trial, q_trial, &
                               mat%dilatancy_cutoff)
         
         ! Assessment of flow functions
         fs_trial = cone_yield_function(stress, ntens, mat, q_trial, sin_phi_mob_trial, gammapss0)
         fc_trial = yield_function_fc(p_trial, q_trial, pp0, chi, mat%alpha)
      
         ! Strategy for return to yield strength and stress calculation
      
         stress_trial = stress
      
         if (sin_psi_mob_trial > mat%sin_psi - ctrl%TOL_phi) then
           tanbeta = 6.0_rk * mat%sin_psi / (3.0_rk-mat%sin_psi)
         else
           tanbeta = 6.0_rk * sin_psi_mob_trial / (3.0_rk-sin_psi_mob_trial)
         end if
      
         ! Verification of the Vertex (incl. trial states in tension beyond the apex)
      
         if ( p_trial <= -0.97_rk*(q_trial*tanbeta+mat%apex) .or. p_trial + mat%apex <= 0.0_rk ) then
      
           gammapss = gammapss0
           pp = pp0
      
           call enforce_vertex(p_trial,q_trial,stress,mat%apex,ntens)
           p = p_trial ; q = q_trial
           
           S = cartesian_to_principal_stress_analytical(ntens,stress)
           sigma3 = maxval((/-maxval(S),ctrl%STRESS_MIN/))
           
           fac = stiffness_factor(sigma3, mat)
           E_t = mat%E0fac * Gref_t * fac
           
           dds_dde = get_elastic_jacobian(E_t,mat%nu,ntens)
           
           fs_trial = 0.0_rk
           fc_trial = 0.0_rk
           flag = 1
           
         end if
         
         ! Plastic corrector (elastic if no surface is violated)
         if (flag == 0) then
           call plastic_corrector(stress_trial, ntens, mat, hc, H_i, dds_dde, chi, Mcs, gammapss0, pp0, p_trial, &
                                  q_trial, sin_phi_mob_trial, sin_psi_mob_trial, fs_trial, fc_trial, stress, gammapss, &
                                  pp, p, q, plastic, converged)
         end if

         ! Failed return mapping or inadmissible end state of the substep: for a trial stress beyond the failure
         ! surface, perfectly plastic return onto the Matsuoka-Nakai failure surface with constant shear hardening,
         ! onto its intersection with the cap if the cap is violated as well
         if (.not. converged .and. sin_phi_mob_trial > mat%sin_phi) then
           call return_mapping_mn_failure_surface(stress_trial, ntens, dds_dde, chi, mat, stress)
           gammapss = gammapss0
           pp = pp0
           call roscoe_pq_voigt(ntens,stress,p,q)
           converged = .true.
           if (yield_function_fc(p, q, pp0, chi, mat%alpha) >= &
               max(ctrl%TOL, ctrl%TOL_YIELD*max(pp0**2, ctrl%STRESS_MIN**2))) then
             call return_mapping_mn_cap_corner(stress_trial, ntens, dds_dde, chi, mat, pp0, hc, stress, pp, converged)
           end if
           if (converged) converged = stress_state_admissible(stress, ntens, chi, mat)
         end if

         gammapss0 = gammapss
         pp0 = pp
         
         ! failed return mapping: repeat this substep and the remaining ones with a refined substep size
         if (.not. converged) then
           if (irefine == ctrl%MAX_REFINE) exit substepping
           irefine = irefine + 1
           stress = stress_sub0
           gammapss0 = gammapss_sub0
           pp0 = pp_sub0
           Gm = Gm_sub0 ; sn = sn_sub0 ; snb = snb_sub0
           nrefine = nrefine*ctrl%SUB_REFINE
         else
           t = t_end
           if (t >= 1.0_rk) exit substepping
         end if
         
      end do substepping

      ! no admissible stress state found: the caller keeps stress, state variables and tangent
      if (.not. converged) then
        stress = stress0
        request_cutback = .true.
        return
      end if
      
    end if
               
     ! Updating state variables and calculating the updated elastic matrix
    
     call roscoe_pq_voigt(ntens,stress,p,q)
     
     dds_dde = get_elastic_jacobian(E_t,mat%nu,ntens)
     
     if (any(ieee_is_nan(stress))) then
       print *, "NaN detected in stress"
       print *, "Stress: ", stress
       print *, "p: ", p, " q: ", q
       print *, "gammapss: ", gammapss
       print *, "pp: ", pp
       print *, "sin_phi_mob_trial: ", sin_phi_mob_trial
       print *, "sin_psi_mob_trial: ", sin_psi_mob_trial
       print *, "Gm: ", Gm, " Gref_t: ", Gref_t, " E_t: ", E_t
       ! the caller keeps stress, state variables and tangent and repeats the increment with a smaller size
       stress = stress0
       request_cutback = .true.
       return
     end if
     
     call commit_brick_state(statev,nstatev,Gm,n_bricks,sn,snb)
     statev(2) = gammapss
     statev(3) = pp
     statev(4) = p
     statev(5) = q
     ! void ratio from the volumetric strain of the increment (dilation positive, Eq. (6.21) in [7]), only
     ! with the dilatancy cut-off
     if (e_max > 0.0_rk) statev(1) = (1.0_rk + statev(1))*exp(dstrain(1) + dstrain(2) + dstrain(3)) - 1.0_rk
     
  end subroutine integrate_increment


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Fraction alpha of the strain increment at which the elastic trial stress from the state at the start of the
  !> increment reaches the Matsuoka-Nakai failure surface (failure_distance = 0): 0 if the start stress lies on
  !> or beyond the failure surface, 1 if the trial stress of the whole increment does not reach it. The trial
  !> stress is the one of the brick predictor of integrate_increment for the fraction of the strain increment.
  !> It moves along a straight line (constant nu) and the elastic domain of the failure criterion is convex, so
  !> that there is one crossing, found by bisection.
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  function failure_fraction(stress0, dstrain, ntens, mat, fac, Gm0, sn0, snb0) result(alpha)
    implicit none

    integer, intent(in) :: ntens
    real(rk), intent(in) :: stress0(ntens)       ! stress at the start of the increment
    real(rk), intent(in) :: dstrain(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: fac                  ! stress-dependent stiffness factor at the start of the increment
    real(rk), intent(in) :: Gm0                  ! brick state at the start of the increment
    real(rk), intent(in) :: sn0(6)
    real(rk), intent(in) :: snb0(6,NBRICKS)
    real(rk) :: alpha

    real(rk) :: a, b, c
    integer(ik) :: iiter

    if (trial_failure_distance(0.0_rk, stress0, dstrain, ntens, mat, fac, Gm0, sn0, snb0) >= 0.0_rk) then
      alpha = 0.0_rk
      return
    end if
    if (trial_failure_distance(1.0_rk, stress0, dstrain, ntens, mat, fac, Gm0, sn0, snb0) <= 0.0_rk) then
      alpha = 1.0_rk
      return
    end if

    ! bisection down to neighbouring numbers
    a = 0.0_rk
    b = 1.0_rk
    do iiter = 1, 200
      c = 0.5_rk*(a + b)
      if (c <= a .or. c >= b) exit
      if (trial_failure_distance(c, stress0, dstrain, ntens, mat, fac, Gm0, sn0, snb0) > 0.0_rk) then
        b = c
      else
        a = c
      end if
    end do

    alpha = a

  end function failure_fraction


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> failure_distance of the trial stress of the brick predictor for the fraction x of the strain increment,
  !> from the stress and the brick state at the start of the increment
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  function trial_failure_distance(x, stress0, dstrain, ntens, mat, fac, Gm0, sn0, snb0) result(dist)
    implicit none

    real(rk), intent(in) :: x
    integer, intent(in) :: ntens
    real(rk), intent(in) :: stress0(ntens)
    real(rk), intent(in) :: dstrain(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: fac
    real(rk), intent(in) :: Gm0
    real(rk), intent(in) :: sn0(6)
    real(rk), intent(in) :: snb0(6,NBRICKS)
    real(rk) :: dist

    real(rk) :: stress(ntens), sn(6), snb(6,NBRICKS), Gm, Gref_t, E_t
    integer(ik) :: n_bricks

    stress = stress0
    Gm = Gm0 ; sn = sn0 ; snb = snb0

    call brick_elastic_predictor(stress,x*dstrain,ntens,mat,fac,sn,snb,Gm,Gref_t,E_t,n_bricks)

    dist = failure_distance(stress, ntens, mat)

  end function trial_failure_distance


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Distance of a stress state to the Matsuoka-Nakai failure surface, sin(phi_mob) - sin(phi), with the
  !> mobilised friction angle clamped as for the trial stress in integrate_increment
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  function failure_distance(stress, ntens, mat) result(dist)
    use compatibility_numgeo_, only: roscoe_pq_voigt, invariants_J2_J3
    implicit none

    integer, intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk) :: dist

    type(controls_ty_) :: ctrl
    real(rk) :: p, q, J2, J3, chi, sin_phi_mob

    call roscoe_pq_voigt(ntens,stress,p,q)
    call invariants_J2_J3(stress,ntens,J2,J3)
    call lode_shape_factor(J2, J3, mat%sin_phi, chi)

    sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)
    if (dabs(sin_phi_mob) >= 1.0_rk) then
      sin_phi_mob = ctrl%PHI_MOB_MAX
    else if (sin_phi_mob > -1.0_rk .and. sin_phi_mob <= 0.0_rk) then
      sin_phi_mob = ctrl%PHI_MOB_MIN
    end if

    dist = sin_phi_mob - mat%sin_phi

  end function failure_distance


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Next substep of the partition of an increment in fractions of the strain increment: up to alpha regular
  !> substeps of the size size_pre, the last one of them takes the remainder up to alpha; from alpha regular
  !> substeps of the size size_sub, the last one takes the remainder up to 1.
  !> After a refinement, a substep is the nrefine-th part of its regular substep. Input is the completed fraction
  !> t; dt is the size of the next substep and t_end the fraction completed after it (exactly the end of the
  !> regular substep where it is reached, and 1 at the end of the increment).
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  subroutine next_substep(t, alpha, size_pre, size_sub, nrefine, dt, t_end)
    implicit none

    real(rk), intent(in) :: t
    real(rk), intent(in) :: alpha
    real(rk), intent(in) :: size_pre
    real(rk), intent(in) :: size_sub
    integer(ik), intent(in) :: nrefine
    real(rk), intent(out) :: dt
    real(rk), intent(out) :: t_end

    real(rk) :: ta, tb       ! start and end of the regular substep which contains t
    integer(8) :: i

    if (t < alpha) then
      i = int(t/size_pre + 1.0e-9_rk, kind=8)
      ta = real(i, kind=rk)*size_pre
      tb = min(real(i + 1, kind=rk)*size_pre, alpha)
    else
      i = int((t - alpha)/size_sub + 1.0e-9_rk, kind=8)
      ta = alpha + real(i, kind=rk)*size_sub
      tb = min(alpha + real(i + 1, kind=rk)*size_sub, 1.0_rk)
    end if

    dt = (tb - ta)/real(nrefine, kind=rk)
    if (t + dt >= tb - 1.0e-9_rk*(tb - ta)) then
      dt = max(tb - t, 0.0_rk)
      t_end = tb
    else
      t_end = t + dt
    end if
    if (t_end >= 1.0_rk - 1.0e-15_rk) t_end = 1.0_rk

  end subroutine next_substep


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Hardening variables for which cone and cap pass through the given stress (first increment of step 1):
  !> gammapss0 from fs = 0 with the mobilised friction angle of the stress (not beyond the failure surface),
  !> pp0 from fc = 0 if it is not set (pp0 <= 0).
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !>* 18.11.2026, J. Machacek - Cap centred at the origin: pp0 without the shift by apex
  !
  subroutine initial_hardening(stress, ntens, mat, gammapss0, pp0)
    use compatibility_numgeo_, only: roscoe_pq_voigt, invariants_J2_J3
    implicit none

    integer, intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(inout) :: gammapss0
    real(rk), intent(inout) :: pp0

    type(controls_ty_) :: ctrl
    real(rk) :: Ei, Eur, p, q, J2, J3, chi, sin_phi_mob

    call cone_moduli(stress, ntens, mat, Ei, Eur)

    call roscoe_pq_voigt(ntens,stress,p,q)
    call invariants_J2_J3(stress,ntens,J2,J3)
    call lode_shape_factor(J2, J3, mat%sin_phi, chi)

    ! mobilised friction angle, clamped to an upper and lower bound, not beyond the failure surface
    sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)
    if (dabs(sin_phi_mob) >= 1.0_rk) then
      sin_phi_mob = ctrl%PHI_MOB_MAX
    else if (sin_phi_mob > -1.0_rk .and. sin_phi_mob <= 0.0_rk) then
      sin_phi_mob = ctrl%PHI_MOB_MIN
    end if
    sin_phi_mob = min(sin_phi_mob, mat%sin_phi)

    gammapss0 = gammapss_on_cone(q, Ei, Eur, mat, sin_phi_mob)
    if (pp0 <= 0.0_rk) pp0 = dsqrt( q**2/(chi*mat%alpha)**2 + max(p, 0.0_rk)**2 )

  end subroutine initial_hardening

         
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> return mapping to the cone (deviatoric) yield surface
  !> Original verison (RCONO) by Leonardo José Cocco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing)
  !>* 09.03.2026, J. Machacek - Precompute expensive tensor operations, use sine of angles directly
  !>* 01.06.2026, J. Machacek - Use helpers and H_GAMMA; df_dg_cone interface (Rf_eta_phi); dead code removed
  !>* 01.07.2026, J. Machacek - Hardening enhancement H_i of the HS-Brick extension: dgammapss = dl*H_GAMMA*H_i (Eq. 22 in [5])
  !>* 03.11.2026, J. Machacek - Optional result converged: convergence of the Newton iteration
  !>* 04.11.2026, J. Machacek - Dilatancy cut-off in the mobilised dilatancy angle
  !>* 10.11.2026, J. Machacek - Moduli of fs from the current stress, derivatives completed (cone_derivatives); inverse applied from the left; converged on yield function and stress residual
  !   
  subroutine return_mapping_yield_surface(stress_trial, ntens, fs_trial, mat, sin_phi_mob, sin_psi_mob, &
                                          dds_dde, gammapss0, gammapss, stress, p, q, chi, &
                                          sin_phi_cs, Mcs, fs, sin_phi_mob_trial, sin_psi_mob_trial, H_i, converged)
    use compatibility_numgeo_, only: matinv4x4, matinv6x6_gauss_jordan, roscoe_pq_voigt, get_eye
    implicit none
    
    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress_trial(ntens)
    real(rk), intent(in) :: fs_trial
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: dds_dde(ntens,ntens)
    real(rk), intent(in) :: gammapss0
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: sin_phi_cs
    real(rk), intent(in) :: Mcs
    real(rk), intent(in) :: sin_phi_mob_trial
    real(rk), intent(in) :: sin_psi_mob_trial
    real(rk), intent(in) :: H_i   ! hardening enhancement factor of the HS-Brick extension (Eq. 24 in [5])
    
    real(rk), intent(out) :: stress(ntens)
    real(rk), intent(out) :: sin_phi_mob
    real(rk), intent(out) :: sin_psi_mob
    real(rk), intent(out) :: gammapss
    real(rk), intent(out) :: p
    real(rk), intent(out) :: q
    real(rk), intent(out) :: fs
    logical, intent(out), optional :: converged
    
    type(controls_ty_) :: ctrl
    
    ! Local variables
    real(rk) :: TOL_fs, TOL_res, zeta, Ei, Eur, sigma3, dsigma3(ntens)
    real(rk) :: hgam   ! H_i-enhanced hardening factor: hgam = H_GAMMA*H_i
    real(rk) :: Eye(ntens, ntens)
    real(rk) :: sigma(ntens)
    real(rk) :: dl, ddl, dgammapss
    real(rk) :: Res(ntens)
    real(rk) :: Xi(ntens, ntens)
    real(rk) :: Xiinv(ntens, ntens)
    real(rk) :: m2(ntens,ntens), m(ntens), n(ntens)
    real(rk) :: ddsdde_m(ntens)
    
    integer(ik) :: iiter
    
    ! Initialize variables and parameters
    iiter = 0
    
    call get_eye(ntens,Eye)
    
    ! Determine starting point
    TOL_res = ctrl%TOL_RESIDUAL * max(maxval(abs(stress_trial)), ctrl%STRESS_MIN)
    hgam = H_GAMMA * H_i
    sigma = stress_trial
    sin_phi_mob = sin_phi_mob_trial
    sin_psi_mob = sin_psi_mob_trial
    gammapss = gammapss0
    
    call cone_moduli(sigma, ntens, mat, Ei, Eur, sigma3=sigma3, dsigma3=dsigma3)
    call cone_derivatives(sigma, ntens, mat, chi, Mcs, sin_psi_mob, gammapss, Ei, Eur, sigma3, dsigma3, m, m2, n, zeta)

    ddsdde_m = matmul(dds_dde, m)

    dl = fs_trial / (dot_product(n, ddsdde_m) - (zeta * hgam))
    stress = stress_trial - dl * ddsdde_m
    dgammapss = dl * hgam
    gammapss = gammapss0 + dgammapss
    
    ! Determine invariants and stresses to evaluate the yield function
    call roscoe_pq_voigt(ntens,stress,p,q)
    
    ! mobilised friciton angle and dilatancy angle
    sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)
    sin_psi_mob = get_mob_dilatancy_angle(sin_phi_mob, sin_phi_cs, mat%apex, Mcs, p, q, &
                    mat%dilatancy_cutoff)
    
    ! Evaluate yield function (moduli of the current stress)
    call cone_moduli(stress, ntens, mat, Ei, Eur, sigma3=sigma3, dsigma3=dsigma3)
    fs = yield_function_fs(q, Ei, Eur, mat%Rf, mat%sin_phi, sin_phi_mob, gammapss)
    
    ! Newton-Raphson iteration loop: converged on the yield function and on the stress residual of the
    ! backward-Euler return
    do
    
      sigma = stress
      call cone_derivatives(sigma, ntens, mat, chi, Mcs, sin_psi_mob, gammapss, Ei, Eur, sigma3, dsigma3, m, m2, n, &
                            zeta)

      ddsdde_m = matmul(dds_dde, m)
      
      Res = stress - (stress_trial - dl * ddsdde_m)

      TOL_fs = max(ctrl%TOL_FS_MIN, ctrl%TOL_YIELD*1.5_rk*q/Ei)
      if (dabs(fs) <= TOL_fs .and. maxval(abs(Res)) <= TOL_res) exit
      if (iiter >= ctrl%MAXITER .or. ieee_is_nan(fs)) exit

      Xi = Eye + dl * matmul(dds_dde, m2)
      
      ! Matrix inversion
      if (ntens == 4) then
        Xiinv = matinv4x4(Xi)
      else
        Xiinv = matinv6x6_gauss_jordan(Xi)
      end if
      
      ! Update plastic multiplier and stress
      ddl = (fs - dot_product(n,matmul(Xiinv,Res))) / (dot_product(n,matmul(Xiinv,ddsdde_m)) - (zeta * hgam))
      dl = dl + ddl
      stress = stress - matmul(Xiinv, Res+ddl*ddsdde_m)
      dgammapss = dl * hgam
      gammapss = gammapss0 + dgammapss
      
      ! Determine invariants and stresses to evaluate the yield function
      call roscoe_pq_voigt(ntens,stress,p,q)

      ! mobilised friciton angle and dilatancy angle
      sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)
      sin_psi_mob = get_mob_dilatancy_angle(sin_phi_mob, sin_phi_cs, mat%apex, Mcs, p, q, &
                      mat%dilatancy_cutoff)
      
      ! Evaluate yield function (moduli of the current stress)
      call cone_moduli(stress, ntens, mat, Ei, Eur, sigma3=sigma3, dsigma3=dsigma3)
      fs = yield_function_fs(q, Ei, Eur, mat%Rf, mat%sin_phi, sin_phi_mob, gammapss)
      
      iiter = iiter + 1
    
    end do
    
    ! yield condition fulfilled within ctrl%MAXITER iterations, up to round-off or reduced by ctrl%TOL_REDUCTION
    ! with respect to the trial state (false for NaN)
    if (present(converged)) converged = dabs(fs) <= max(TOL_fs, ctrl%TOL_ROUNDOFF*1.5_rk*q/Ei, &
                                                        ctrl%TOL_REDUCTION*dabs(fs_trial))
    
  end subroutine return_mapping_yield_surface      
    
                   
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> return mapping to the cap yield surface  
  !> Original verison (RTAPA) by Leonardo José Cocco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing)
  !>* 09.03.2026, J. Machacek - Precompute expensive tensor operations, use sine of angles directly
  !>* 01.06.2026, J. Machacek - Use yield_function_fc; df_dg_cap interface (apex); dead code removed
  !>* 03.11.2026, J. Machacek - Optional result converged: convergence of the Newton iteration
  !>* 10.11.2026, J. Machacek - Converged on yield function and stress residual; inverse applied from the left; unused arguments Eur, Ei removed
  !>* 18.11.2026, J. Machacek - Cap centred at the origin (interfaces of yield_function_fc and df_dg_cap, tolerance relative to pp0**2)
  ! 
  subroutine return_mapping_cap_surface(stress_trial, ntens, fc_trial, mat, dds_dde, pp0, pp, &
                                        p_trial, q_trial, stress, p, q, chi, Mcs, fc, hc, converged)
    use compatibility_numgeo_, only: matinv4x4, matinv6x6_gauss_jordan, roscoe_pq_voigt, get_eye
    implicit none
  
    integer, intent(in) :: ntens
  
    real(rk), intent(in) :: stress_trial(ntens)
    real(rk), intent(in) :: fc_trial
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: dds_dde(ntens, ntens)
    real(rk), intent(in) :: pp0
    real(rk), intent(in) :: p_trial
    real(rk), intent(in) :: q_trial
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: Mcs
    real(rk), intent(in) :: hc
  
    real(rk), intent(out) :: stress(ntens)
    real(rk), intent(out) :: pp
    real(rk), intent(out) :: p
    real(rk), intent(out) :: q
    real(rk), intent(out) :: fc
    logical, intent(out), optional :: converged
  
    ! Local variables
    real(rk) :: zetac
    real(rk) :: TOL_fc, TOL_res
    real(rk) :: dpp
    real(rk) :: Eye(ntens, ntens)
    real(rk) :: sigma(ntens)
    real(rk) :: dlc, ddlc
    real(rk) :: Res(ntens)
    real(rk) :: Xi(ntens, ntens)
    real(rk) :: Xiinv(ntens, ntens)
    real(rk) :: w(ntens), w2(ntens, ntens), u(ntens)
    real(rk) :: ddsdde_w(ntens)
    
    type(controls_ty_) :: ctrl
  
    integer :: iiter
  
    ! Initialize variables and parameters
    iiter = 0
  
    call get_eye(ntens,Eye)
  
    ! Determine starting point
    TOL_fc = ctrl%TOL_YIELD * max(pp0**2, ctrl%STRESS_MIN**2)
    TOL_res = ctrl%TOL_RESIDUAL * max(maxval(abs(stress_trial)), ctrl%STRESS_MIN)
    sigma = stress_trial
    pp = pp0
  
    call df_dg_cap(sigma, ntens, w, w2, u, zetac, chi, mat%alpha, pp)

    ddsdde_w = matmul(dds_dde, w)

    dlc = fc_trial / (dot_product(u, ddsdde_w) - (zetac * hc))
    stress = stress_trial - dlc * ddsdde_w
    dpp = dlc * hc
    pp = pp0 + dpp
  
    ! Determine invariants and stresses to evaluate the yield function
    call roscoe_pq_voigt(ntens,stress,p,q)

    ! Evaluate cap yield function
    fc = yield_function_fc(p, q, pp, chi, mat%alpha)
  
    ! Newton-Raphson iteration loop: converged on the yield function and on the stress residual of the
    ! backward-Euler return
    do
  
      sigma = stress
      call df_dg_cap(sigma, ntens, w, w2, u, zetac, chi, mat%alpha, pp)
      
      ddsdde_w = matmul(dds_dde, w)
    
      Res = stress - (stress_trial - dlc * ddsdde_w)

      if (dabs(fc) <= TOL_fc .and. maxval(abs(Res)) <= TOL_res) exit
      if (iiter >= ctrl%MAXITER .or. ieee_is_nan(fc)) exit

      Xi = Eye + dlc * matmul(dds_dde, w2)
  
      ! Matrix inversion
      if (ntens == 4) then
        Xiinv = matinv4x4(Xi)
      else
        Xiinv = matinv6x6_gauss_jordan(Xi)
      end if
  
      ! Update plastic multiplier and stress
      ddlc = (fc - dot_product(u, matmul(Xiinv, Res))) / (dot_product(u,matmul(Xiinv, ddsdde_w)) - (zetac * hc))
      dlc = dlc + ddlc
      stress = stress - matmul(Xiinv, Res + ddlc * ddsdde_w)
  
      ! Determine invariants and stresses to evaluate the yield function
      call roscoe_pq_voigt(ntens,stress,p,q)

      ! Update state variables
      dpp = dlc * hc
      pp = pp0 + dpp
  
      ! Evaluate cap yield function
      fc = yield_function_fc(p, q, pp, chi, mat%alpha)
  
      iiter = iiter + 1
  
    end do
  
    ! yield condition fulfilled within ctrl%MAXITER iterations, up to round-off or reduced by ctrl%TOL_REDUCTION
    ! with respect to the trial state (false for NaN)
    if (present(converged)) converged = dabs(fc) <= max(TOL_fc, ctrl%TOL_ROUNDOFF*pp**2, &
                                                        ctrl%TOL_REDUCTION*dabs(fc_trial))
  
  end subroutine return_mapping_cap_surface
  
                   
                   
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> Mixed return mapping to both cone and cap yield surfaces  
  !> Original verison (RMIXTO) by Leonardo José Cocco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing)
  !>* 09.03.2026, J. Machacek - Precompute expensive tensor operations, use sine of angles directly
  !>* 01.06.2026, J. Machacek - Use helpers and H_GAMMA; df_dg_cone/df_dg_cap interfaces; dead code removed
  !>* 01.07.2026, J. Machacek - Hardening enhancement H_i of the HS-Brick extension for cone and cap (Eqs. 22-23 in [5])
  !>* 03.11.2026, J. Machacek - Optional result converged: convergence of the Newton iteration
  !>* 04.11.2026, J. Machacek - Dilatancy cut-off in the mobilised dilatancy angle
  !>* 10.11.2026, J. Machacek - Moduli of fs from the current stress, derivatives completed (cone_derivatives); inverse applied from the left; converged on yield functions and stress residual; optional lower bound of sigma3 (calibration)
  !>* 18.11.2026, J. Machacek - Cap centred at the origin (interfaces of yield_function_fc and df_dg_cap, tolerance relative to pp0**2)
  ! 
  subroutine return_mapping_mixed_surface(stress_trial, ntens, fs_trial, mat, sin_phi_mob, sin_psi_mob, &
                    dds_dde, gammapss0, gammapss, stress, p, q, chi, sin_phi_cs, Mcs, fs, fc_trial, &
                    fc, pp0, pp, p_trial, q_trial, hc, sin_phi_mob_trial, sin_psi_mob_trial, H_i, converged, stress_min)
    use compatibility_numgeo_, only: matinv4x4, matinv6x6_gauss_jordan, roscoe_pq_voigt, get_eye
    implicit none
  
    integer, intent(in) :: ntens
  
    real(rk), intent(in) :: stress_trial(ntens)
    real(rk), intent(in) :: fs_trial
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: dds_dde(ntens, ntens)
    real(rk), intent(in) :: gammapss0
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: sin_phi_cs
    real(rk), intent(in) :: Mcs
    real(rk), intent(in) :: fc_trial
    real(rk), intent(in) :: pp0
    real(rk), intent(in) :: p_trial
    real(rk), intent(in) :: q_trial
    real(rk), intent(in) :: hc
    real(rk), intent(in) :: sin_phi_mob_trial
    real(rk), intent(in) :: sin_psi_mob_trial
    real(rk), intent(in) :: H_i   ! hardening enhancement factor of the HS-Brick extension (Eq. 24 in [5])
  
    real(rk), intent(out) :: stress(ntens)
    real(rk), intent(out) :: sin_phi_mob
    real(rk), intent(out) :: sin_psi_mob
    real(rk), intent(out) :: gammapss
    real(rk), intent(out) :: p
    real(rk), intent(out) :: q
    real(rk), intent(out) :: fs
    real(rk), intent(out) :: fc
    real(rk), intent(out) :: pp
    logical, intent(out), optional :: converged
    real(rk), intent(in), optional :: stress_min   ! lower bound of sigma3 for the moduli of fs (default:
                                                   ! ctrl%STRESS_MIN)
  
    ! Local variables
    real(rk) :: zeta, zetac
    real(rk) :: TOL_fs, TOL_fc, TOL_res, Ei, Eur, sigma3, dsigma3(ntens)
    real(rk) :: hgam   ! H_i-enhanced hardening factor: hgam = H_GAMMA*H_i
    real(rk) :: dgammapss, dpp
    real(rk) :: Eye(ntens, ntens)
    real(rk) :: sigma(ntens)
    real(rk) :: dl, ddl, dlc, ddlc
    real(rk) :: Res(ntens)
    real(rk) :: Xi(ntens, ntens)
    real(rk) :: Xiinv(ntens, ntens)
    real(rk) :: Omega11, Omega12, Omega21, Omega22
    real(rk) :: Omegafs, Omegafc
    real(rk) :: m2(ntens,ntens), m(ntens), n(ntens)
    real(rk) :: w(ntens), w2(ntens, ntens), u(ntens)
    real(rk) :: ddsdde_m(ntens), ddsdde_w(ntens)
    
    type(controls_ty_) :: ctrl
  
    integer :: iiter
  
    ! Initialize variables and parameters
    iiter = 0
  
    call get_eye(ntens,Eye)
  
    ! Determine starting point
    TOL_fc = ctrl%TOL_YIELD * max(pp0**2, ctrl%STRESS_MIN**2)
    TOL_res = ctrl%TOL_RESIDUAL * max(maxval(abs(stress_trial)), ctrl%STRESS_MIN)
    hgam = H_GAMMA * H_i
    sigma = stress_trial
    sin_phi_mob = sin_phi_mob_trial
    sin_psi_mob = sin_psi_mob_trial
    gammapss = gammapss0
  
    call cone_moduli(sigma, ntens, mat, Ei, Eur, stress_min, sigma3, dsigma3)
    call cone_derivatives(sigma, ntens, mat, chi, Mcs, sin_psi_mob, gammapss, Ei, Eur, sigma3, dsigma3, m, m2, n, zeta)
  
    pp = pp0
  
    call df_dg_cap(sigma, ntens, w, w2, u, zetac, chi, mat%alpha, pp)
  
  
    ! Compute coupling matrix components
    ddsdde_m = matmul(dds_dde, m)
    ddsdde_w = matmul(dds_dde, w)
    Omega11 = -(zeta * hgam) + dot_product(n, ddsdde_m)
    Omega12 = dot_product(n, ddsdde_w)
    Omega21 = dot_product(u, ddsdde_m)
    Omega22 = -(zetac * hc) + dot_product(u, ddsdde_w)
  
    ! Initial plastic multipliers from 2x2 system
    dl = (fs_trial * Omega22 - fc_trial * Omega12) / (Omega11 * Omega22 - Omega12 * Omega21)
    dlc = (fc_trial * Omega11 - fs_trial * Omega21) / (Omega11 * Omega22 - Omega12 * Omega21)
  
    stress = stress_trial - (dl * ddsdde_m + dlc * ddsdde_w)
    dgammapss = dl * hgam
    dpp = dlc * hc
    gammapss = gammapss0 + dgammapss
    pp = pp0 + dpp
  
    ! Determine invariants and stresses to evaluate the yield functions
    call roscoe_pq_voigt(ntens,stress,p,q)

    ! mobilised friciton angle and dilatancy angle
    sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)
    sin_psi_mob = get_mob_dilatancy_angle(sin_phi_mob, sin_phi_cs, mat%apex, Mcs, p, q, &
                    mat%dilatancy_cutoff)
  
    ! Evaluate yield functions (moduli of the current stress)
    call cone_moduli(stress, ntens, mat, Ei, Eur, stress_min, sigma3, dsigma3)
    fs = yield_function_fs(q, Ei, Eur, mat%Rf, mat%sin_phi, sin_phi_mob, gammapss)
  
    fc = yield_function_fc(p, q, pp, chi, mat%alpha)
  
    ! Newton-Raphson iteration loop: converged on the yield functions and on the stress residual of the
    ! backward-Euler return
    do
  
      sigma = stress
      call cone_derivatives(sigma, ntens, mat, chi, Mcs, sin_psi_mob, gammapss, Ei, Eur, sigma3, dsigma3, m, m2, n, &
                            zeta)
      call df_dg_cap(sigma, ntens, w, w2, u, zetac, chi, mat%alpha, pp)
      
      ddsdde_m = matmul(dds_dde, m)
      ddsdde_w = matmul(dds_dde, w)
  
      Res = stress - (stress_trial - dl * ddsdde_m - dlc * ddsdde_w)

      TOL_fs = max(ctrl%TOL_FS_MIN, ctrl%TOL_YIELD*1.5_rk*q/Ei)
      if (dabs(fs) <= TOL_fs .and. dabs(fc) <= TOL_fc .and. maxval(abs(Res)) <= TOL_res) exit
      if (iiter >= ctrl%MAXITER .or. ieee_is_nan(fs) .or. ieee_is_nan(fc)) exit

      Xi = Eye + dl * matmul(dds_dde, m2) + dlc * matmul(dds_dde, w2)
  
      ! Matrix inversion
      if (ntens == 4) then
        Xiinv = matinv4x4(Xi)
      else
        Xiinv = matinv6x6_gauss_jordan(Xi)
      end if
  
      ! Compute coupling matrix components
      Omega11 = dot_product(n, matmul(Xiinv, ddsdde_m)) - (zeta * hgam)
      Omega12 = dot_product(n, matmul(Xiinv, ddsdde_w))
      Omega21 = dot_product(u, matmul(Xiinv, ddsdde_m))
      Omega22 = dot_product(u, matmul(Xiinv, ddsdde_w)) - (zetac * hc)
  
      Omegafs = fs - dot_product(n, matmul(Xiinv, Res))
      Omegafc = fc - dot_product(u, matmul(Xiinv, Res))
  
      ! Update plastic multipliers from 2x2 system
      ddl = (Omegafs * Omega22 - Omegafc * Omega12) / (Omega11 * Omega22 - Omega12 * Omega21)
      ddlc = (Omegafc * Omega11 - Omegafs * Omega21) / (Omega11 * Omega22 - Omega12 * Omega21)
      dl = dl + ddl
      dlc = dlc + ddlc
      stress = stress - matmul(Xiinv, Res + ddl*ddsdde_m + ddlc*ddsdde_w)
  
      ! Determine invariants and stresses to evaluate the yield functions
      call roscoe_pq_voigt(ntens,stress,p,q)

      ! mobilised friciton angle and dilatancy angle
      sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)
      sin_psi_mob = get_mob_dilatancy_angle(sin_phi_mob, sin_phi_cs, mat%apex, Mcs, p, q, &
                      mat%dilatancy_cutoff)
    
      ! Update state variables
      dgammapss = dl * hgam
      dpp = dlc * hc
      gammapss = gammapss0 + dgammapss
      pp = pp0 + dpp
  
      ! Evaluate yield functions (moduli of the current stress)
      call cone_moduli(stress, ntens, mat, Ei, Eur, stress_min, sigma3, dsigma3)
      fs = yield_function_fs(q, Ei, Eur, mat%Rf, mat%sin_phi, sin_phi_mob, gammapss)
  
      fc = yield_function_fc(p, q, pp, chi, mat%alpha)
  
      iiter = iiter + 1
  
    end do
  
    ! yield condition fulfilled within ctrl%MAXITER iterations, up to round-off or reduced by ctrl%TOL_REDUCTION
    ! with respect to the trial state (false for NaN)
    if (present(converged)) converged = dabs(fs) <= max(TOL_fs, ctrl%TOL_ROUNDOFF*1.5_rk*q/Ei, &
                                                        ctrl%TOL_REDUCTION*dabs(fs_trial)) .and. &
                                        dabs(fc) <= max(TOL_fc, ctrl%TOL_ROUNDOFF*pp**2, &
                                                        ctrl%TOL_REDUCTION*dabs(fc_trial))
  
  end subroutine return_mapping_mixed_surface


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Return of a trial stress onto the Matsuoka-Nakai failure surface as second surface of the cone: the stress
  !> follows from return_mapping_mn_failure_surface (closed form, flow rule of the cone at failure). The cone
  !> follows the stress onto the failure surface, gammapss = gamma_f with fs(stress, gamma_f) = 0, if it lies
  !> inside the failure surface at the returned stress (gamma_f > gammapss0); otherwise it stays where it is
  !> (gammapss = gammapss0, fs < 0). valid is false if the hardening of the cone alone would need more than the
  !> plastic strain of the return, gamma_f - gammapss0 > hgam dl: the failure surface is then not active and
  !> the stress follows from the return onto the cone.
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  subroutine return_mapping_two_surface(stress_trial, ntens, dds_dde, chi, mat, gammapss0, H_i, stress, gammapss, p, q, &
                                        valid)
    use compatibility_numgeo_, only: roscoe_pq_voigt
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress_trial(ntens)
    real(rk), intent(in) :: dds_dde(ntens,ntens)
    real(rk), intent(in) :: chi
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: gammapss0
    real(rk), intent(in) :: H_i   ! hardening enhancement factor of the HS-Brick extension (Eq. 24 in [5])
    real(rk), intent(out) :: stress(ntens)
    real(rk), intent(out) :: gammapss
    real(rk), intent(out) :: p
    real(rk), intent(out) :: q
    logical, intent(out) :: valid

    real(rk) :: p_trial, q_trial, dl, gamma_f, Ei, Eur
    real(rk) :: hgam   ! H_i-enhanced hardening factor: hgam = H_GAMMA*H_i

    call return_mapping_mn_failure_surface(stress_trial, ntens, dds_dde, chi, mat, stress)

    call roscoe_pq_voigt(ntens, stress, p, q)
    call roscoe_pq_voigt(ntens, stress_trial, p_trial, q_trial)

    ! plastic multiplier of the return (q = q_trial - 3 G dl)
    dl = (q_trial - q)/(3.0_rk*dds_dde(4,4))

    ! plastic shear strain for which the cone passes through the returned stress
    call cone_moduli(stress, ntens, mat, Ei, Eur)
    gamma_f = gammapss_on_cone(q, Ei, Eur, mat, mat%sin_phi)

    gammapss = gammapss0
    if (gamma_f < huge(1.0_rk)) gammapss = max(gammapss0, gamma_f)

    hgam = H_GAMMA * H_i
    valid = gamma_f - gammapss0 <= hgam*dl*(1.0_rk + 1.0e-6_rk) + 1.0e-14_rk

  end subroutine return_mapping_two_surface


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Plastic corrector of a (sub)increment: stress and hardening variables for a given trial stress.
  !> Cone and failure surface: a trial stress beyond the Matsuoka-Nakai failure surface is returned onto it with
  !> the cone as second surface (return_mapping_two_surface), unless the cone alone needs less plastic strain;
  !> then, and for a violated cone inside the failure surface, the stress is returned onto the cone
  !> (return_mapping_yield_surface), and onto the failure surface if this return ends beyond it. The stress is
  !> continuous at the transition between both returns.
  !> Cap: if the cap is violated at the resulting stress (or by the trial stress alone), the trial stress is
  !> returned onto the cap, onto cone and cap if the cone is violated there (return_mapping_mixed_surface), and
  !> onto the intersection of failure surface and cap (return_mapping_mn_cap_corner, the cone follows the
  !> stress) if that state lies beyond the failure surface or the mixed return fails.
  !> Without a violated surface the trial stress and the hardening variables are returned unchanged.
  !> converged is false if a return mapping fails or the stress state is inadmissible (stress_state_admissible).
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !>* 14.11.2026, J. Machacek - Cap violated from the tolerance of its return mapping (relative to (pp0 + apex)**2); tolerance ctrl%TOL of the failure criterion after the cap return
  !>* 18.11.2026, J. Machacek - Cap centred at the origin (interface of yield_function_fc, tolerance relative to pp0**2)
  !
  subroutine plastic_corrector(stress_trial, ntens, mat, hc, H_i, dds_dde, chi, Mcs, gammapss0, pp0, p_trial, q_trial, &
                               sin_phi_mob_trial, sin_psi_mob_trial, fs_trial, fc_trial, stress, gammapss, pp, p, q, &
                               plastic, converged)
    use compatibility_numgeo_, only: roscoe_pq_voigt
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress_trial(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: hc
    real(rk), intent(in) :: H_i   ! hardening enhancement factor of the HS-Brick extension (Eq. 24 in [5])
    real(rk), intent(in) :: dds_dde(ntens,ntens)
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: Mcs
    real(rk), intent(in) :: gammapss0
    real(rk), intent(in) :: pp0
    real(rk), intent(in) :: p_trial
    real(rk), intent(in) :: q_trial
    real(rk), intent(in) :: sin_phi_mob_trial
    real(rk), intent(in) :: sin_psi_mob_trial
    real(rk), intent(in) :: fs_trial
    real(rk), intent(in) :: fc_trial
    real(rk), intent(out) :: stress(ntens)
    real(rk), intent(out) :: gammapss
    real(rk), intent(out) :: pp
    real(rk), intent(out) :: p
    real(rk), intent(out) :: q
    logical, intent(inout) :: plastic   ! set to true if a surface is active
    logical, intent(out) :: converged

    type(controls_ty_) :: ctrl
    real(rk) :: fs, fc, sin_phi_mob, sin_psi_mob
    real(rk) :: stress_corner(ntens), pp_corner, Ei, Eur, gamma_f
    logical :: beyond, valid, cap_active
    real(rk) :: tol_fc

    ! elastic: trial state
    stress = stress_trial
    gammapss = gammapss0
    pp = pp0
    p = p_trial
    q = q_trial
    converged = .true.
    cap_active = .false.

    ! trial stress beyond the Matsuoka-Nakai failure surface
    beyond = sin_phi_mob_trial > mat%sin_phi

    ! value of the cap yield function from which the cap counts as violated: the tolerance of its return
    ! mapping (relative to pp0**2), so that a state returned onto the cap is not active again
    tol_fc = max(ctrl%TOL, ctrl%TOL_YIELD*max(pp0**2, ctrl%STRESS_MIN**2))

    if (fs_trial >= ctrl%TOL .or. beyond) then

      !
      ! Cone and failure surface
      !

      plastic = .true.

      ! trial stress beyond the failure surface: the return onto it is the solution unless the cone alone needs
      ! less plastic strain (a cone which is not violated stays where it is or follows the stress)
      valid = .false.
      if (beyond) then
        call return_mapping_two_surface(stress_trial, ntens, dds_dde, chi, mat, gammapss0, H_i, stress, gammapss, p, q, &
                                        valid)
        if (fs_trial < ctrl%TOL) valid = .true.
      end if

      if (.not. valid) then

        call return_mapping_yield_surface(stress_trial,ntens,fs_trial,mat,sin_phi_mob,sin_psi_mob,dds_dde,gammapss0, &
                                          gammapss,stress,p,q,chi,mat%sin_phi_cs,Mcs,fs,sin_phi_mob_trial, &
                                          sin_psi_mob_trial,H_i,converged)

        ! return onto the cone beyond the failure surface: both surfaces
        if (converged) then
          if (sin_phi_mob > mat%sin_phi) then
            call return_mapping_two_surface(stress_trial, ntens, dds_dde, chi, mat, gammapss0, H_i, stress, gammapss, &
                                            p, q, valid)
          end if
        end if

      end if

      if (converged) cap_active = yield_function_fc(p, q, pp0, chi, mat%alpha) >= tol_fc

    else if (fc_trial >= tol_fc) then

      plastic = .true.
      cap_active = .true.

    end if

    if (cap_active) then

      !
      ! Cap, with the cone or the failure surface if they are violated at the returned stress
      !

      call return_mapping_cap_surface(stress_trial,ntens,fc_trial,mat,dds_dde,pp0,pp,p_trial,q_trial,stress,p,q,chi, &
                                      Mcs,fc,hc,converged)

      if (converged) then

        sin_phi_mob = mob_sin_phi(p, q, chi, mat%apex)

        fs = cone_yield_function(stress, ntens, mat, q, sin_phi_mob, gammapss0)

        gammapss = gammapss0

        if (fs >= ctrl%TOL) then
          call return_mapping_mixed_surface(stress_trial,ntens,fs_trial,mat,sin_phi_mob,sin_psi_mob,dds_dde,gammapss0, &
                                            gammapss,stress,p,q,chi,mat%sin_phi_cs,Mcs,fs,fc_trial,fc,pp0,pp,p_trial, &
                                            q_trial,hc,sin_phi_mob_trial,sin_psi_mob_trial,H_i,converged)
        end if

        ! beyond the failure surface (or failed mixed return): intersection of failure surface and cap, the cone
        ! follows the stress as in return_mapping_two_surface
        valid = converged
        if (valid) valid = sin_phi_mob <= mat%sin_phi*(1.0_rk + ctrl%TOL)
        if (.not. valid) then
          call return_mapping_mn_cap_corner(stress_trial, ntens, dds_dde, chi, mat, pp0, hc, stress_corner, pp_corner, &
                                            converged)
          if (converged) then
            stress = stress_corner
            pp = pp_corner
            call roscoe_pq_voigt(ntens, stress, p, q)
            call cone_moduli(stress, ntens, mat, Ei, Eur)
            gamma_f = gammapss_on_cone(q, Ei, Eur, mat, mat%sin_phi)
            gammapss = gammapss0
            if (gamma_f < huge(1.0_rk)) gammapss = max(gammapss0, gamma_f)
          end if
        end if

      end if

    end if

    if (converged) converged = stress_state_admissible(stress, ntens, chi, mat)

  end subroutine plastic_corrector

  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> Calculate HS yield function for the Matsuoka-Nakai yield function (Eq. 7.54 in Benz [3])
  !> The present implementation differs from the Equation provided in [3] in that it 
  !> the whole yield function is multiplied by the inverse of the mobilisation factor. 
  !> The mobilisation factor entails a singularity in its definition, multiplication by its inverse
  !> has proven to be a robust countermeasure [4]
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version
  !
  function yield_function_fs(q, Ei, Eur, Rf, sin_phi, sin_phi_mob, gammapss0) result(fs)
    implicit none
    real(rk), intent(in) :: q
    real(rk), intent(in) :: Ei
    real(rk), intent(in) :: Eur
    real(rk), intent(in) :: Rf
    real(rk), intent(in) :: sin_phi
    real(rk), intent(in) :: sin_phi_mob
    real(rk), intent(in) :: gammapss0
    real(rk) :: fs

    real(rk) :: eta_phi, eta_phi_mob
    real(rk) :: mobilization_factor
  
    ! Stress ratio terms: (1 - sin(angle)) / sin(angle)
    eta_phi  = (1.0_rk - sin_phi)  / sin_phi
    eta_phi_mob = (1.0_rk - sin_phi_mob) / sin_phi_mob
    mobilization_factor = (eta_phi_mob - Rf * eta_phi) * sin_phi_mob / (1.0_rk - sin_phi_mob)
  
    fs = 1.5_rk * q / Ei - (1.5_rk * q / Eur + gammapss0) * mobilization_factor
  
  end function yield_function_fs


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Moduli Ei and Eur of the shear yield function fs for a stress state: stress-dependent with the minor
  !> compressive principal stress sigma3 of this state (stiffness_factor), not below stress_min. With the moduli
  !> of the current stress, fs is a function of stress and gammapss alone. Optionally sigma3 and its derivative
  !> with respect to the stress are returned (largest_principal_stress; zero at the lower bound).
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  subroutine cone_moduli(stress, ntens, mat, Ei, Eur, stress_min, sigma3, dsigma3)
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(out) :: Ei
    real(rk), intent(out) :: Eur
    real(rk), intent(in), optional :: stress_min        ! lower bound of sigma3 (default: ctrl%STRESS_MIN)
    real(rk), intent(out), optional :: sigma3           ! minor compressive principal stress, not below the bound
    real(rk), intent(out), optional :: dsigma3(ntens)   ! derivative of sigma3 with respect to the stress

    type(controls_ty_) :: ctrl
    real(rk) :: smax, dsmax(ntens), s3, s3_min, fac

    s3_min = ctrl%STRESS_MIN
    if (present(stress_min)) s3_min = stress_min

    call largest_principal_stress(stress, ntens, smax, dsmax)
    s3 = max(-smax, s3_min)

    fac = stiffness_factor(s3, mat)
    Ei  = mat%Ei  * fac
    Eur = mat%Eur * fac

    if (present(sigma3)) sigma3 = s3
    if (present(dsigma3)) then
      if (-smax > s3_min) then
        dsigma3 = -dsmax
      else
        dsigma3 = 0.0_rk
      end if
    end if

  end subroutine cone_moduli


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Shear yield function fs (yield_function_fs) of a stress state with the moduli of this state (cone_moduli).
  !> q and sin_phi_mob are those of the stress.
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  function cone_yield_function(stress, ntens, mat, q, sin_phi_mob, gammapss, stress_min) result(fs)
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: q
    real(rk), intent(in) :: sin_phi_mob
    real(rk), intent(in) :: gammapss
    real(rk), intent(in), optional :: stress_min   ! lower bound of sigma3 (default: ctrl%STRESS_MIN)
    real(rk) :: fs

    real(rk) :: Ei, Eur

    call cone_moduli(stress, ntens, mat, Ei, Eur, stress_min)

    fs = yield_function_fs(q, Ei, Eur, mat%Rf, mat%sin_phi, sin_phi_mob, gammapss)

  end function cone_yield_function


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Plastic shear strain gammapss for which the cone passes through a stress state with the deviatoric stress q
  !> and the mobilised friction angle sin_phi_mob: fs = 0 (yield_function_fs) solved for gammapss. For
  !> sin_phi_mob = sin_phi this is the value at which the cone reaches the Matsuoka-Nakai failure surface
  !> (mobilisation factor 1 - Rf). huge is returned if no finite value exists (vanishing mobilisation factor).
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  pure function gammapss_on_cone(q, Ei, Eur, mat, sin_phi_mob) result(gammapss)
    implicit none

    real(rk), intent(in) :: q
    real(rk), intent(in) :: Ei
    real(rk), intent(in) :: Eur
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: sin_phi_mob
    real(rk) :: gammapss

    real(rk) :: mobilization_factor

    mobilization_factor = ((1.0_rk - sin_phi_mob)/sin_phi_mob - mat%Rf_eta_phi) * sin_phi_mob / (1.0_rk - sin_phi_mob)

    if (mobilization_factor <= 1.0e-12_rk) then
      gammapss = huge(1.0_rk)
    else
      gammapss = 1.5_rk*q/(Ei*mobilization_factor) - 1.5_rk*q/Eur
    end if

  end function gammapss_on_cone


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Largest principal stress smax (least compressive, -sigma3) and its derivative with respect to the stress in
  !> Voigt notation (derivatives with respect to the shear components: both symmetric tensor components).
  !> Principal stresses and directions follow from the Jacobi iteration (cartesian_to_principal_stress), which
  !> is accurate also for equal principal stresses; the closed-form solution loses half of the digits there,
  !> which is too coarse for the convergence of the return mappings (ctrl%TOL_YIELD).
  !> The derivative is the eigenprojection of smax. If the two (or all three) largest principal stresses are
  !> equal, smax has a kink; the mean of the eigenprojections is returned, which is the derivative for stress
  !> changes that keep them equal.
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  subroutine largest_principal_stress(stress, ntens, smax, dsmax)
    use compatibility_numgeo_, only: cartesian_to_principal_stress
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    real(rk), intent(out) :: smax
    real(rk), intent(out) :: dsmax(ntens)

    type(controls_ty_) :: ctrl
    real(rk) :: N1(3), N2(3), N3(3), S1, S2, S3, tol, P(3,3)
    integer(ik) :: i, j

    ! principal stresses S1 <= S2 <= S3 and their directions
    call cartesian_to_principal_stress(ntens, stress, N1, N2, N3, S1, S2, S3)
    smax = S3

    tol = 1.0e-9_rk*max(abs(S1), abs(S3), ctrl%STRESS_MIN)

    if (S3 - S2 > tol) then

      ! simple
      do j = 1, 3
        do i = 1, 3
          P(i,j) = N3(i)*N3(j)
        end do
      end do

    else if (S2 - S1 > tol) then

      ! double: mean of the two eigenprojections
      do j = 1, 3
        do i = 1, 3
          P(i,j) = 0.5_rk*(N3(i)*N3(j) + N2(i)*N2(j))
        end do
      end do

    else

      ! triple
      P = 0.0_rk
      do i = 1, 3
        P(i,i) = 1.0_rk/3.0_rk
      end do

    end if

    dsmax(1) = P(1,1)
    dsmax(2) = P(2,2)
    dsmax(3) = P(3,3)
    dsmax(4) = 2.0_rk*P(1,2)
    if (ntens == 6) then
      dsmax(5) = 2.0_rk*P(1,3)
      dsmax(6) = 2.0_rk*P(2,3)
    end if

  end subroutine largest_principal_stress


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.06.2026
  !
  !> Mobilised friction angle (sine) from the Roscoe invariants p, q and the
  !> Lode-dependent shape factor chi: sin(phi_mob) = 3 q / (6 chi (p+apex) + q)
  !> An isotropic stress state (q = 0) has no mobilised friction, also at the apex.
  !
  !>### History
  !>* 01.06.2026, J. Machacek - Initial version (extracted from repeated inline expression)
  !>* 03.11.2026, J. Machacek - q = 0 returns zero instead of NaN at the apex
  !
  pure function mob_sin_phi(p, q, chi, apex) result(sin_phi_mob)
    implicit none
    real(rk), intent(in) :: p
    real(rk), intent(in) :: q
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: apex
    real(rk) :: sin_phi_mob

    if (q <= 0.0_rk) then
      sin_phi_mob = 0.0_rk
      return
    end if

    sin_phi_mob = 3.0_rk * q / (6.0_rk * chi * (p + apex) + q)

  end function mob_sin_phi


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.06.2026
  !
  !> Cap yield function of the Hardening Soil model (Matsuoka-Nakai): an ellipse in the p-q plane with its centre
  !> in the origin and the half-axes pp and chi*alpha*pp (Eq. (7.58) in [3]),
  !>   fc = (q/(chi*alpha))^2 + <p>^2 - pp^2   with <p> = max(p, 0).
  !> The cap closes the elastic domain towards compression. A tensile mean stress does not contribute: on the
  !> tensile side of the isotropic axis the stress is bounded by the cone and its apex, not by the cap.
  !
  !>### History
  !>* 01.06.2026, J. Machacek - Initial version (extracted from repeated inline expression)
  !>* 18.11.2026, J. Machacek - Cap centred at the origin instead of shifted by apex = c cot(phi); no contribution of a tensile mean stress
  !
  pure function yield_function_fc(p, q, pp, chi, alpha) result(fc)
    implicit none
    real(rk), intent(in) :: p
    real(rk), intent(in) :: q
    real(rk), intent(in) :: pp
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: alpha
    real(rk) :: fc

    fc = (q / (chi*alpha))**2 + max(p, 0.0_rk)**2 - pp**2

  end function yield_function_fc


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.06.2026
  !
  !> Stress-dependent stiffness factor ((sigma3+apex)/(pref+apex))**m.
  !> Evaluated once per stress point and reused for Ei, Eur and hc, so that the
  !> expensive power is computed a single time instead of two or three times.
  !
  !>### History
  !>* 01.06.2026, J. Machacek - Initial version
  !
  pure function stiffness_factor(sigma3, mat) result(fac)
    implicit none
    real(rk), intent(in) :: sigma3
    type(material_properties_ty_), intent(in) :: mat
    real(rk) :: fac

    fac = ((sigma3 + mat%apex) * mat%inv_pref_apex) ** mat%m

  end function stiffness_factor


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2026
  !
  !> Admissibility of the stress state after a return mapping: finite components, no tension beyond
  !> the apex (p + apex >= 0, q = 0 at the apex, both within round-off) and a mobilised friction angle
  !> not beyond the Matsuoka-Nakai failure surface (sin(phi_mob) <= (1 + ctrl%TOL_FAILURE) sin(phi)).
  !> The shape factor chi is the one used in the return mapping.
  !
  !>### History
  !>* 03.11.2026, J. Machacek - Initial version
  !
  function stress_state_admissible(stress, ntens, chi, mat) result(admissible)
    use compatibility_numgeo_, only: roscoe_pq_voigt
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    real(rk), intent(in) :: chi
    type(material_properties_ty_), intent(in) :: mat
    logical :: admissible

    type(controls_ty_) :: ctrl
    real(rk) :: p, q, tol_roundoff

    admissible = all(ieee_is_finite(stress))
    if (.not. admissible) return

    call roscoe_pq_voigt(ntens, stress, p, q)

    ! round-off of q and p + apex, e.g. at the apex set by enforce_vertex
    tol_roundoff = 1.0e-12_rk*max(abs(p), mat%apex, ctrl%STRESS_MIN)

    if (q <= tol_roundoff) then
      admissible = p + mat%apex >= -tol_roundoff
    else
      admissible = p + mat%apex > 0.0_rk
      if (admissible) admissible = mob_sin_phi(p, q, chi, mat%apex) <= mat%sin_phi*(1.0_rk + ctrl%TOL_FAILURE)
    end if

  end function stress_state_admissible


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2026
  !
  !> Perfectly plastic return of a trial stress onto the Matsuoka-Nakai failure surface
  !> q = Mcs (p + apex) with Mcs = chi*Mc; the hardening variables are not changed. The flow rule is
  !> the one of the cone at failure (mobilised dilatancy angle equal to psi, zero with the dilatancy cut-off
  !> once e >= e_max): the gradient of the plastic potential consists of dq/dsigma and the isotropic part
  !> 2 sin(psi)/(3 - sin(psi)) (see df_dg_cone), i.e. a plastic volumetric strain of 6 sin(psi)/(3 - sin(psi))
  !> per unit plastic shear strain.
  !> For isotropic elasticity the return keeps the Lode angle and thus chi, so that the plastic
  !> multiplier follows in closed form. Trial states in the apex region are returned to the apex.
  !> A trial stress on or inside the failure surface is returned unchanged.
  !
  !>### History
  !>* 03.11.2026, J. Machacek - Initial version
  !>* 09.11.2026, J. Machacek - Zero dilatancy with the dilatancy cut-off (e >= e_max)
  !
  subroutine return_mapping_mn_failure_surface(stress_trial, ntens, dds_dde, chi, mat, stress)
    use compatibility_numgeo_, only: roscoe_pq_voigt
    implicit none
    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress_trial(ntens)
    real(rk), intent(in) :: dds_dde(ntens,ntens)
    real(rk), intent(in) :: chi
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(out) :: stress(ntens)

    real(rk) :: p_trial, q_trial, p, q, G, K, Mcs, Mpsi, dl

    call roscoe_pq_voigt(ntens, stress_trial, p_trial, q_trial)

    ! shear and bulk modulus of the isotropic elastic operator
    G = dds_dde(4,4)
    K = dds_dde(1,1) - 4.0_rk/3.0_rk*G

    Mcs  = chi*mat%Mc
    ! no plastic volume change once the void ratio has reached e_max (dilatancy cut-off)
    if (mat%dilatancy_cutoff) then
      Mpsi = 0.0_rk
    else
      Mpsi = 6.0_rk*mat%sin_psi/(3.0_rk - mat%sin_psi)
    end if

    ! plastic multiplier from q - Mcs (p + apex) = 0
    dl = (q_trial - Mcs*(p_trial + mat%apex)) / (3.0_rk*G + K*Mcs*Mpsi)

    if (dl <= 0.0_rk) then
      stress = stress_trial
      return
    end if

    q = q_trial - 3.0_rk*G*dl
    p = p_trial + K*Mpsi*dl

    if (q <= 0.0_rk .or. p + mat%apex <= 0.0_rk) then
      call enforce_vertex(p, q, stress, mat%apex, ntens)
      return
    end if

    ! deviator of the trial stress scaled to q (Lode angle unchanged), mean stress -p
    stress = stress_trial
    stress(1:3) = stress_trial(1:3) + p_trial
    stress = stress*(q/q_trial)
    stress(1:3) = stress(1:3) - p

  end subroutine return_mapping_mn_failure_surface


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2026
  !
  !> Return of a trial stress onto the intersection of the Matsuoka-Nakai failure surface q = Mcs (p + apex)
  !> (flow rule as in return_mapping_mn_failure_surface, multiplier dlf) and the cap fc = 0 (associated flow,
  !> multiplier dlc, hardening pp = pp0 + hc*dlc). Both flow directions are radial in the deviatoric plane,
  !> so that chi is constant and the return reduces to the p-q plane (backward Euler, <p> = max(p, 0)):
  !>   p + 2 K dlc <p> = p_trial + K Mpsi dlf,   q (1 + 6 G dlc/(chi alpha)^2) = q_trial - 3 G dlf.
  !> With q = Mcs (p + apex), dlf is eliminated and p follows for a given dlc (corner_state). dlc is the root of
  !> the cap yield function at this state, fc(dlc) = (Mc/alpha)^2 (p + apex)^2 + <p>^2 - (pp0 + hc dlc)^2, which
  !> decreases monotonically: it is positive at dlc = 0 if the cap is violated on the failure surface, and not
  !> positive at dlc = (sqrt(fc(0) + pp0^2) - pp0)/hc. The root is found with a Newton iteration inside this
  !> bracket (bisection if a Newton step leaves it). valid is false if the cap is not violated on the failure
  !> surface or dlf is negative (the intersection is then not the solution), if the iteration does not converge
  !> or if the result is not finite.
  !
  !>### History
  !>* 03.11.2026, J. Machacek - Initial version
  !>* 09.11.2026, J. Machacek - Zero dilatancy with the dilatancy cut-off (e >= e_max)
  !>* 18.11.2026, J. Machacek - Cap centred at the origin: scalar equation for dlc instead of the quadratic equation of the shifted cap
  !
  subroutine return_mapping_mn_cap_corner(stress_trial, ntens, dds_dde, chi, mat, pp0, hc, stress, pp, valid)
    use compatibility_numgeo_, only: roscoe_pq_voigt
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress_trial(ntens)
    real(rk), intent(in) :: dds_dde(ntens,ntens)
    real(rk), intent(in) :: chi
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: pp0
    real(rk), intent(in) :: hc
    real(rk), intent(out) :: stress(ntens)
    real(rk), intent(out) :: pp
    logical, intent(out) :: valid

    integer, parameter :: MAXITER_CORNER = 100

    type(controls_ty_) :: ctrl
    real(rk) :: p_trial, q_trial, p, q, G, K, Mcs, Mpsi
    real(rk) :: c2, beta, kappa, N0, dlc, dlc_lo, dlc_hi, dlc_new, fc, dfc, tol, dlf
    integer :: iiter
    logical :: converged

    stress = stress_trial
    pp = pp0
    valid = .false.

    call roscoe_pq_voigt(ntens, stress_trial, p_trial, q_trial)
    if (q_trial <= 0.0_rk) return
    if (.not. (hc > 0.0_rk)) return

    ! shear and bulk modulus of the isotropic elastic operator
    G = dds_dde(4,4)
    K = dds_dde(1,1) - 4.0_rk/3.0_rk*G

    Mcs  = chi*mat%Mc
    ! no plastic volume change once the void ratio has reached e_max (dilatancy cut-off)
    if (mat%dilatancy_cutoff) then
      Mpsi = 0.0_rk
    else
      Mpsi = 6.0_rk*mat%sin_psi/(3.0_rk - mat%sin_psi)
    end if

    c2    = (mat%Mc/mat%alpha)**2
    beta  = 6.0_rk*G/(chi*mat%alpha)**2
    kappa = K*Mpsi*Mcs/(3.0_rk*G)
    N0    = p_trial + K*Mpsi*q_trial/(3.0_rk*G)

    ! state on the failure surface without cap flow: the cap has to be violated there
    dlc = 0.0_rk
    call corner_state(dlc, p, fc, dfc)
    if (.not. (fc > 0.0_rk)) return

    ! bracket of the root: p does not increase with dlc, so that fc(dlc) <= fc(0) + pp0**2 - (pp0 + hc*dlc)**2
    dlc_lo = 0.0_rk
    dlc_hi = (sqrt(fc + pp0**2) - pp0)/hc
    tol = ctrl%TOL_YIELD*max(pp0**2, ctrl%STRESS_MIN**2)

    converged = .false.
    do iiter = 1, MAXITER_CORNER
      ! Newton step; bisection if it leaves the bracket
      dlc_new = dlc_hi
      if (dfc < 0.0_rk) dlc_new = dlc - fc/dfc
      if (.not. (dlc_new > dlc_lo .and. dlc_new < dlc_hi)) dlc_new = 0.5_rk*(dlc_lo + dlc_hi)
      if (dlc_new == dlc_lo .or. dlc_new == dlc_hi) then
        ! bracket at the resolution of the numbers
        converged = .true.
        exit
      end if
      dlc = dlc_new
      call corner_state(dlc, p, fc, dfc)
      if (.not. ieee_is_finite(fc)) return
      if (abs(fc) <= tol) then
        converged = .true.
        exit
      end if
      if (fc > 0.0_rk) then
        dlc_lo = dlc
      else
        dlc_hi = dlc
      end if
    end do
    if (.not. converged) return

    dlf = (q_trial - Mcs*(p + mat%apex)*(1.0_rk + beta*dlc))/(3.0_rk*G)
    if (dlf < 0.0_rk) return

    pp = pp0 + hc*dlc
    q  = Mcs*(p + mat%apex)

    if (.not. (ieee_is_finite(p) .and. ieee_is_finite(q)) .or. p + mat%apex <= 0.0_rk) then
      pp = pp0
      return
    end if

    ! deviator of the trial stress scaled to q (Lode angle unchanged), mean stress -p
    stress(1:3) = stress_trial(1:3) + p_trial
    stress = stress*(q/q_trial)
    stress(1:3) = stress(1:3) - p

    valid = .true.

  contains

    ! mean stress p on the failure surface for the cap multiplier x, cap yield function there and its derivative
    subroutine corner_state(x, p_x, fc_x, dfc_x)
      real(rk), intent(in) :: x
      real(rk), intent(out) :: p_x, fc_x, dfc_x
      real(rk) :: N, dN, D, dD, dp, pp_x

      N  = N0 - kappa*mat%apex*(1.0_rk + beta*x)
      dN = -kappa*mat%apex*beta
      D  = 1.0_rk + kappa*(1.0_rk + beta*x)
      dD = kappa*beta
      ! volumetric cap flow in compression only
      if (N > 0.0_rk) then
        D  = D + 2.0_rk*K*x
        dD = dD + 2.0_rk*K
      end if
      p_x = N/D
      dp  = (dN - p_x*dD)/D
      pp_x = pp0 + hc*x

      fc_x  = c2*(p_x + mat%apex)**2 + max(p_x, 0.0_rk)**2 - pp_x**2
      dfc_x = 2.0_rk*(c2*(p_x + mat%apex) + max(p_x, 0.0_rk))*dp - 2.0_rk*pp_x*hc

    end subroutine corner_state

  end subroutine return_mapping_mn_cap_corner
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 27.12.2025
  !
  !> Returns the elastic tangent operator 
  !
  !>### History
  !>* 27.12.2025, J. Machacek - Initial version
  !>* 09.03.2026, J. Machacek - Interface takes apex as argument
  !
  subroutine enforce_vertex(p,q,stress,apex,ntens)
    implicit none
    
    integer, intent(in) :: ntens
    real(rk), intent(inout) :: p
    real(rk), intent(inout) :: q
    real(rk), intent(inout) :: stress(ntens)
    real(rk), intent(in) :: apex
    
    p = -apex
    q = 0.0_rk
    stress = 0.0_rk
    stress(1:3) = -p
           
  end subroutine enforce_vertex
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> Returns the elastic tangent operator 
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version
  !
  function get_elastic_jacobian(E,nu,ntens) result(dds_dde)
    implicit none
    
    real(rk), intent(in) :: E
    real(rk), intent(in) :: nu
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens,ntens) :: dds_dde
    
    real(rk) :: lambda, mu
    integer(ik) :: i, j
    
    dds_dde = 0.0_rk
    
    lambda = E*nu / ((1.0_rk - 2.0_rk*nu)*(1.0_rk + nu))
    mu = E / (2.0_rk*(1.0_rk + nu))
    
    do i = 1, 3
      do j = 1, 3
        dds_dde(j,i) = lambda
      end do
      dds_dde(i,i) = lambda + 2.0_rk*mu
    end do
    
    do i = 4, ntens
      dds_dde(i,i) = mu
    end do
      
  end function get_elastic_jacobian

  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 23.12.2025
  !
  !> Calculates the Lode angle dependent shape factor chi for deviatoric yield surface rounding.
  !
  !>### History
  !>* 23.12.2025, J. Machacek - Initial version
  !>* 06.03.2026, J. Machacek - Add safeguards for acos argument to avoid NaN
  !
  pure subroutine lode_shape_factor(J2, J3, sin_phi, chi)
    use precision_, only: rk
    implicit none
    
    real(rk), intent(in) :: J2          ! Second deviatoric stress invariant
    real(rk), intent(in) :: J3          ! Third deviatoric stress invariant
    real(rk), intent(in) :: sin_phi     ! Friction angle (sine)
    real(rk), intent(out) :: chi        ! Lode angle dependent shape factor
    
    real(rk) :: sin3theta, delta2, denom, acos_arg
    real(rk) :: sqrt3, pi_third, one_sixth, delta, theta, upsilon
    
    ! Constants
    sqrt3 = sqrt(3.0_rk)
    pi_third = pi / 3.0_rk
    one_sixth = 1.0_rk / 6.0_rk
    
    ! Lode angle from sin(3*theta) = -3*sqrt(3)/2 * J3 / J2^(3/2)
    if (abs(J2) <= 1.0e-6_rk) then
      theta = 0.0_rk
    else
      sin3theta = -1.5_rk * sqrt3 * J3 / (J2 * sqrt(J2))
      ! Clamp to [-1, 1] to avoid NaN from asin
      if (sin3theta >= 1.0_rk) then
        theta = pi / 6.0_rk  ! asin(1)/3
      else if (sin3theta <= -1.0_rk) then
        theta = -pi / 6.0_rk  ! asin(-1)/3
      else
        theta = asin(sin3theta) / 3.0_rk
      end if
    end if
    
    ! Shape parameter delta from friction angle
    delta = (3.0_rk - sin_phi) / (3.0_rk + sin_phi)
    
    ! Precompute delta^2 and denominator term
    delta2 = delta * delta
    denom = delta2 - delta + 1.0_rk
    
    ! Argument for acos in upsilon calculation
    acos_arg = -1.0_rk + 13.5_rk * delta2 * (1.0_rk - delta)**2 / (denom * denom * denom) * sin(3.0_rk * theta)**2
    
    ! Clamp acos argument to [-1, 1]
    acos_arg = max(-1.0_rk, min(1.0_rk, acos_arg))
    
    ! Upsilon calculation (different branches for theta <= 0 and theta > 0)
    if (theta <= 0.0_rk) then
      upsilon = one_sixth * acos(acos_arg)
    else
      upsilon = pi_third - one_sixth * acos(acos_arg)
    end if
    
    ! Lode angle dependent shape factor chi
    chi = sqrt3 * delta / (2.0_rk * sqrt(denom) * cos(upsilon))
    
  end subroutine lode_shape_factor
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 23.12.2025
  !
  !> Calculate mobilized dilatancy angle: Rowe's stress-dilatancy relation
  !>   sin(psi_mob) = (sin(phi_mob) - sin(phi_cs)) / (1 - sin(phi_mob) sin(phi_cs)).
  !> Below the critical-state friction angle phi_cs, where Rowe's relation is contractive, the larger (less
  !> contractive) value of Rowe's relation and of the contractive branch -1/10 (Mcs pcsp^(1/15) - eta) is used.
  !> The mobilised dilatancy angle is thus continuous in the stress; the contractive branch alone does not
  !> vanish at phi_cs.
  !
  !>### History
  !>* 23.12.2025, J. Machacek - Initial version
  !>* 09.03.2026, J. Machacek - Add safeguards (limit to [-1,1])
  !>* 01.06.2026, J. Machacek - Interface: pass precomputed apex instead of (phi, c) - removes a dtan per call
  !>* 03.11.2026, J. Machacek - eta = 0 for q = 0 (no NaN at the apex)
  !>* 04.11.2026, J. Machacek - Optional argument cutoff (dilatancy cut-off)
  !>* 10.11.2026, J. Machacek - Continuous at phi_cs: below phi_cs the larger value of Rowe's relation and the contractive branch
  !
  pure function get_mob_dilatancy_angle(sin_phi_mob, sin_phi_cs, apex, Mcs, p, q, cutoff) result(sin_psi_mob)
    implicit none
    real(rk), intent(in) :: sin_phi_mob
    real(rk), intent(in) :: sin_phi_cs
    real(rk), intent(in) :: apex
    real(rk), intent(in) :: Mcs
    real(rk), intent(in) :: p
    real(rk), intent(in) :: q
    logical, intent(in), optional :: cutoff   ! dilatancy cut-off: void ratio at e_max

    real(rk) :: sin_psi_mob
    
    real(rk) :: eta
    real(rk) :: pcsp
    real(rk) :: denom
    real(rk), parameter :: LIM = 1.0_rk - 1e-12_rk
    
    ! dilatancy cut-off (Eq. (6.20b) in [7]): zero mobilised dilatancy angle once the void ratio has
    ! reached e_max
    if (present(cutoff)) then
      if (cutoff) then
        sin_psi_mob = 0.0_rk
        return
      end if
    end if

    ! Rowe's stress-dilatancy relation
    denom = 1.0_rk - sin_phi_mob * sin_phi_cs
    if (abs(denom) < 1.0e-12_rk) denom = sign(1.0e-12_rk, denom)
    sin_psi_mob = (sin_phi_mob - sin_phi_cs) / denom

    ! below phi_cs: contractive branch where it is less contractive than Rowe's relation
    if (sin_phi_mob < sin_phi_cs) then
      
      if (q <= 0.0_rk) then
        eta = 0.0_rk
      else
        eta = dabs(q / (p + apex))
      end if
      denom = Mcs * sin_phi_mob * (1.0_rk - sin_phi_cs)
      if (abs(denom) < 1.0e-12_rk) denom = sign(1.0e-12_rk, denom)
      
      ! Protect dlog from negative inputs during extreme trial overshoots
      pcsp = abs((eta * sin_phi_cs * (1.0_rk - sin_phi_mob)) / denom)
      pcsp = max(1.0e-12_rk, pcsp)
      
      sin_psi_mob = max(sin_psi_mob, -1.0_rk/10.0_rk * ( Mcs * dexp(1.0_rk/15.0_rk*dlog(pcsp)) - eta ))
      
    end if
    
    ! Prevent the flow potential from inverting in df_dg_cone
    sin_psi_mob = max(-LIM, min(LIM, sin_psi_mob))
    
  end function get_mob_dilatancy_angle


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Derivatives of the mobilised dilatancy angle (sine) of get_mob_dilatancy_angle with respect to the Roscoe
  !> invariants p and q for constant chi, with sin(phi_mob) = mob_sin_phi(p, q, chi, apex). Zero where the
  !> mobilised dilatancy angle is constant (dilatancy cut-off, q = 0, limits).
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  pure subroutine mob_dilatancy_angle_derivatives(p, q, chi, apex, sin_phi_cs, Mcs, cutoff, dpsi_dp, dpsi_dq)
    implicit none

    real(rk), intent(in) :: p
    real(rk), intent(in) :: q
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: apex
    real(rk), intent(in) :: sin_phi_cs
    real(rk), intent(in) :: Mcs
    logical, intent(in) :: cutoff   ! dilatancy cut-off: void ratio at e_max
    real(rk), intent(out) :: dpsi_dp
    real(rk), intent(out) :: dpsi_dq

    real(rk) :: pa, Dphi, sin_phi_mob, ds_dp, ds_dq
    real(rk) :: denom, rowe, drowe, eta, pcsp, term, contractive
    real(rk), parameter :: LIM = 1.0_rk - 1e-12_rk

    dpsi_dp = 0.0_rk
    dpsi_dq = 0.0_rk

    if (cutoff) return

    pa = p + apex
    if (q <= 0.0_rk .or. pa <= 0.0_rk) return

    ! mobilised friction angle (mob_sin_phi) and its derivatives
    Dphi = 6.0_rk * chi * pa + q
    sin_phi_mob = 3.0_rk * q / Dphi
    ds_dq =  18.0_rk * chi * pa / (Dphi*Dphi)
    ds_dp = -18.0_rk * chi * q / (Dphi*Dphi)

    ! Rowe's relation
    denom = 1.0_rk - sin_phi_mob * sin_phi_cs
    if (abs(denom) < 1.0e-12_rk) return
    rowe = (sin_phi_mob - sin_phi_cs) / denom
    drowe = (1.0_rk - sin_phi_cs*sin_phi_cs) / (denom*denom)

    if (sin_phi_mob < sin_phi_cs) then

      ! contractive branch where it is less contractive than Rowe's relation
      eta = q / pa
      denom = Mcs * sin_phi_mob * (1.0_rk - sin_phi_cs)
      if (abs(denom) < 1.0e-12_rk) return
      pcsp = abs((eta * sin_phi_cs * (1.0_rk - sin_phi_mob)) / denom)

      if (pcsp > 1.0e-12_rk) then
        term = Mcs * dexp(1.0_rk/15.0_rk*dlog(pcsp))
      else
        term = Mcs * dexp(1.0_rk/15.0_rk*dlog(1.0e-12_rk))
      end if
      contractive = -1.0_rk/10.0_rk * ( term - eta )

      if (contractive > rowe) then
        if (abs(contractive) >= LIM) return
        ! d ln(pcsp) = d eta/eta - d sin_phi_mob (1/(1 - sin_phi_mob) + 1/sin_phi_mob)
        if (pcsp > 1.0e-12_rk) then
          dpsi_dq = -1.0_rk/10.0_rk * term/15.0_rk * ( 1.0_rk/q - ds_dq/(sin_phi_mob*(1.0_rk - sin_phi_mob)))
          dpsi_dp = -1.0_rk/10.0_rk * term/15.0_rk * (-1.0_rk/pa - ds_dp/(sin_phi_mob*(1.0_rk - sin_phi_mob)))
        end if
        dpsi_dq = dpsi_dq + 1.0_rk/10.0_rk / pa
        dpsi_dp = dpsi_dp - 1.0_rk/10.0_rk * eta / pa
        return
      end if

    end if

    if (abs(rowe) >= LIM) return
    dpsi_dq = drowe * ds_dq
    dpsi_dp = drowe * ds_dp

  end subroutine mob_dilatancy_angle_derivatives
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 13.08.2022
  !
  !> Pass material properties into derived type mat
  !
  !>### History
  !>* 13.08.2022, J. Machacek - Initial version
  !>* 01.06.2026, J. Machacek - Precompute sin_phi_cs, eta_phi, Rf_eta_phi, inv_pref_apex; reuse eta_phi in phi_mob_lim
  !>* 01.07.2026, J. Machacek - HS-Brick: read gamma07/G0ref (props 15/16), precompute Gur_ref, E0fac, Gm_max, exp_hi
  !                           - and the brick string properties; guard nprops, G0ref >= Gur_ref and gamma07 > 0
  !
  subroutine material_collect_properties(self,props,nprops)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: pi
    implicit none
  
    integer(ik), intent(in) :: nprops
    real(rk), dimension(nprops), intent(in) :: props
    class(material_properties_ty_), intent(inout) :: self
    
    if (nprops < 16) then
      error stop "hardening_soil_MN_bricks: at least 16 material properties required (props(15)=gamma07, props(16)=G0ref)"
    end if
     
    self%E50 = props(1)
    self%Eoed = props(2)
    self%Eur = props(3)
    self%m = props(4)
    self%c = props(5)
    self%phi = props(6)*pi/180.0_rk
    self%psi = props(7)*pi/180.0_rk
    self%nu = props(8)
    self%pref = props(9)
    self%K0nc = props(10)
    self%Rf = props(11)
    self%Ei = props(12)
    self%alpha = props(13)
    self%Hpp = props(14)
    self%gamma07 = props(15)
    self%G0 = props(16)
    
    self%ctan_phi = (1.0_rk/dtan(self%phi))
    self%sin_phi = dsin(self%phi)
    self%sin_psi = dsin(self%psi)
    self%Mc = 6.0_rk*self%sin_phi/(3.0_rk-self%sin_phi)
    
    self%apex = self%c * self%ctan_phi
    
    ! Precomputed constants used in the hot loops (added 01.06.2026, J. Machacek)
    self%sin_phi_cs    = (self%sin_phi - self%sin_psi) / (1.0_rk - self%sin_phi*self%sin_psi)
    self%eta_phi       = (1.0_rk - self%sin_phi) / self%sin_phi
    self%Rf_eta_phi    = self%Rf * self%eta_phi
    self%inv_pref_apex = 1.0_rk / (self%pref + self%apex)
    
    self%Ks = self%Eur/(3.0_rk*(1.0_rk-2.0_rk*self%nu))
    self%Kc = self%Eoed/(3.0_rk*(1.0_rk-2.0_rk*self%nu))
    
    ! limit mobilised friciton angle
    self%phi_mob_lim = 1.0_rk / (1.0_rk + self%Rf_eta_phi)
    
    ! BRICK small-strain extension (added 01.07.2026, J. Machacek)
    self%E0fac   = 2.0_rk*(1.0_rk + self%nu)
    self%Gur_ref = self%Eur / self%E0fac
    
    if (self%G0 < self%Gur_ref) then
      error stop "hardening_soil_MN_bricks: G0ref (props(16)) must not be smaller than Gur_ref = Eur_ref/(2(1+nu))"
    end if
    if (self%G0 > self%Gur_ref .and. self%gamma07 <= 0.0_rk) then
      error stop "hardening_soil_MN_bricks: gamma07 (props(15)) must be positive"
    end if
    
    self%Gm_max = self%G0 / self%Gur_ref
    self%exp_hi = 1.0_rk + self%Eur / (2.0_rk*self%E50)
    
    call brick_string_properties(self%gamma07, self%G0, self%Gur_ref, self%sl, self%snbp)
  
  end subroutine material_collect_properties
  
  
  !  
  ! BRICK small-strain extension (HS-Brick, Cudny & Truty [5])
  !
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.07.2026
  !
  !> Compute string lengths sl and stiffness proportions snbp of the NBRICKS bricks. The discretisation
  !> is automatic, based on the Santos & Correia / Hardin-Drnevich S-curve with the HSS parameters
  !> gamma07 and G0ref (see Fig. 4 in [5]): the stiffness range (G0-Gur)/G0 is split into NBRICKS equal
  !> steps and the string length of each brick is the shear strain invariant at the mid-height of its step.
  !> The S-curve is G_sec/G0 = 1/(1 + a gamma/gamma07) with a = 3/7 (factor 7/3 of the string lengths): the secant
  !> shear modulus is 0.700 G0 at gamma07. HS-Small uses a = 0.385 (0.722 G0), its gamma07 is smaller by 1/1.113.
  !> For G0 = Gur all string lengths and stiffness proportions vanish (degeneration to the base HS model).
  !> Original verison (StringProps_SC) kindly provided by M. Cudny
  !
  !>### History
  !>* 01.07.2026, J. Machacek - Initial version (refactoring, modernizing)
  !>* 14.11.2026, J. Machacek - Comments: gamma07 is the shear strain at a secant shear modulus of 0.700 G0 (a = 3/7)
  !
  subroutine brick_string_properties(gamma07, G0, Gur, sl, snbp)
    implicit none
    
    real(rk), intent(in) :: gamma07       ! shear strain at a secant shear modulus of 0.700 G0
    real(rk), intent(in) :: G0            ! small-strain reference shear modulus
    real(rk), intent(in) :: Gur           ! minimal reference shear modulus (all bricks active)
    real(rk), intent(out) :: sl(NBRICKS)  ! string lengths
    real(rk), intent(out) :: snbp(NBRICKS)! stiffness proportions (delta omega in [5])
    
    real(rk) :: rng, drng, gGmax, h1
    integer(ik) :: jb
    
    rng  = (G0 - Gur) / G0
    drng = rng / real(NBRICKS, kind=rk)
    
    ! string lengths from the inverted S-curve at the mid-height of each stiffness step
    h1 = 7.0_rk/3.0_rk * gamma07
    gGmax = 1.0_rk
    do jb = 1, NBRICKS
      gGmax = gGmax - drng
      sl(jb) = h1 * (dsqrt(1.0_rk/(gGmax + 0.5_rk*drng)) - 1.0_rk)
    end do
    
    ! stiffness proportions of the bricks, here constant
    snbp = drng
    
  end subroutine brick_string_properties
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.07.2026
  !
  !> Shear strain invariant gamma = sqrt(3/2 e:e) of a strain tensor in Voigt notation with
  !> tensorial shear components (order 11,22,33,12,13,23, no engineering gammas). The invariant is
  !> insensitive to the volumetric part of eps (projection onto the deviatoric plane in strain space).
  !> Original verison (gam_inv) kindly provided by M. Cudny
  !
  !>### History
  !>* 01.07.2026, J. Machacek - Initial version (refactoring, modernizing; clamp radicand at zero)
  !
  pure function strain_gamma_invariant(eps) result(gam)
    implicit none
    
    real(rk), intent(in) :: eps(6)
    real(rk) :: gam
    
    real(rk) :: h1
    
    h1 = eps(1)**2 + eps(2)**2 + eps(3)**2 - eps(1)*eps(2) - eps(2)*eps(3) - eps(1)*eps(3) &
         + 3.0_rk*(eps(4)**2 + eps(5)**2 + eps(6)**2)
    
    gam = dsqrt(max(h1, 0.0_rk))
    
  end function strain_gamma_invariant
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.07.2026
  !
  !> Bricks strain history update for a single (sub-)increment dsn (Box 1 in [5]): the man strain sn is
  !> advanced by dsn; every brick whose strain distance to the man (measured by the shear strain invariant)
  !> exceeds its string length is dragged along the relative distance vector until the string is taut again.
  !> Returns the actual reference tangent shear modulus Gref_t = G0*(1 - sum of active stiffness proportions),
  !> not below Gur_ref, valid after application of dsn, and the number of active (dragged) bricks.
  !> Original verison (G_Brick_Gam) kindly provided by M. Cudny
  !
  !>### History
  !>* 01.07.2026, J. Machacek - Initial version (refactoring, modernizing)
  !>* 04.11.2026, J. Machacek - Gref_t >= Gur_ref (round-off reset the brick state in read_brick_state)
  !
  subroutine update_bricks(sn, snb, dsn, mat, Gref_t, n_bricks)
    implicit none
    
    real(rk), intent(inout) :: sn(6)              ! man strain (tensorial shear components)
    real(rk), intent(inout) :: snb(6,NBRICKS)     ! brick strains (tensorial shear components)
    real(rk), intent(in) :: dsn(6)                ! strain (sub-)increment of the man
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(out) :: Gref_t               ! actual reference tangent shear modulus
    integer(ik), intent(out) :: n_bricks          ! number of active (dragged) bricks
    
    real(rk) :: snt(6), mb(6)
    real(rk) :: dist, rel, omega
    integer(ik) :: jb
    
    n_bricks = 0
    omega = 0.0_rk
    
    snt = sn + dsn
    
    do jb = 1, NBRICKS
      
      mb = snt - snb(:,jb)
      dist = strain_gamma_invariant(mb)
      
      if (dist > mat%sl(jb)) then
        ! string is taut: drag the brick along the relative distance vector
        n_bricks = n_bricks + 1
        rel = (dist - mat%sl(jb)) / dist
        snb(:,jb) = snb(:,jb) + rel * mb
        omega = omega + mat%snbp(jb)
      end if
      
    end do
    
    sn = snt
    ! Gur_ref <= Gref_t: with all bricks active, round-off of the sum of the stiffness proportions must not give
    ! Gref_t < Gur_ref (Gm < 1 is the marker of an uninitialised brick state in read_brick_state)
    Gref_t = max(mat%G0 * (1.0_rk - omega), mat%Gur_ref)

  end subroutine update_bricks
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.07.2026
  !
  !> Elastic stress predictor with BRICK small-strain stiffness degradation (Box 2 in [5]).
  !> The strain increment dstrain (Voigt notation, engineering shear strains) is converted to tensorial
  !> shear components and split into sub-increments such that the shear strain invariant per sub-increment
  !> does not exceed GAMMA_SUB_MAX. For each sub-increment, the bricks are moved first (update_bricks) and
  !> the stress is then integrated with the resulting actual stiffness E_t = 2(1+nu)*Gref_t*fac, i.e. the
  !> piecewise constant incremental tangent of the stepwise S-curve. The stiffness ratio Gm (minimum of
  !> Gref_t/Gur_ref over the loading history) is updated per sub-increment.
  !> Note that the barotropy factor fac is frozen at the stress state passed in by the caller.
  !> Optionally, the mean Young's modulus E_mean of the sub-increments is returned: the stress is linear in the
  !> strain increment with the operator of E_mean as long as the piecewise constant moduli do not change.
  !
  !>### History
  !>* 01.07.2026, J. Machacek - Initial version
  !>* 03.11.2026, J. Machacek - Optional result E_mean (consistent tangent)
  !
  subroutine brick_elastic_predictor(stress, dstrain, ntens, mat, fac, sn, snb, Gm, Gref_t, E_t, n_bricks, E_mean)
    implicit none
    
    integer(ik), intent(in) :: ntens
    real(rk), intent(inout) :: stress(ntens)      ! in: stress at increment start, out: trial stress
    real(rk), intent(in) :: dstrain(ntens)        ! strain increment (Voigt, engineering shear strains)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: fac                   ! stress-dependent stiffness factor (frozen)
    real(rk), intent(inout) :: sn(6)              ! man strain (tensorial shear components)
    real(rk), intent(inout) :: snb(6,NBRICKS)     ! brick strains (tensorial shear components)
    real(rk), intent(inout) :: Gm                 ! stiffness ratio Gm (monotonically non-increasing)
    real(rk), intent(out) :: Gref_t               ! actual reference tangent shear modulus (last sub-increment)
    real(rk), intent(out) :: E_t                  ! actual Young's modulus (last sub-increment)
    integer(ik), intent(out) :: n_bricks          ! number of active bricks (last sub-increment)
    real(rk), intent(out), optional :: E_mean     ! mean Young's modulus of the sub-increments
    
    real(rk) :: dsn_total(6), dsn_sub(6), dstrain_sub(ntens)
    real(rk) :: dds_dde_sub(ntens,ntens)
    real(rk) :: gam_inc
    integer(ik) :: k, nsub
    
    ! strain increment with tensorial shear components (out-of-plane shears vanish for ntens = 4)
    dsn_total = 0.0_rk
    dsn_total(1:3) = dstrain(1:3)
    dsn_total(4) = 0.5_rk*dstrain(4)
    if (ntens == 6) then
      dsn_total(5) = 0.5_rk*dstrain(5)
      dsn_total(6) = 0.5_rk*dstrain(6)
    end if
    
    ! sub-incrementation: shear strain invariant per sub-increment limited to GAMMA_SUB_MAX
    gam_inc = strain_gamma_invariant(dsn_total)
    nsub = max(1_ik, ceiling(gam_inc/GAMMA_SUB_MAX, kind=ik))
    
    dsn_sub = dsn_total/real(nsub, kind=rk)
    dstrain_sub = dstrain/real(nsub, kind=rk)
    
    if (present(E_mean)) E_mean = 0.0_rk
    
    do k = 1, nsub
      
      ! move the bricks and obtain the tangent stiffness valid for this sub-increment
      call update_bricks(sn, snb, dsn_sub, mat, Gref_t, n_bricks)
      
      ! stiffness ratio: minimum over the loading history (Sect. 3.1 in [5])
      Gm = min(Gm, Gref_t/mat%Gur_ref)
      
      ! actual Young's modulus (strain- and stress-dependent) and stress integration
      E_t = mat%E0fac * Gref_t * fac
      
      dds_dde_sub = get_elastic_jacobian(E_t,mat%nu,ntens)
      stress = stress + matmul(dds_dde_sub,dstrain_sub)
      
      if (present(E_mean)) E_mean = E_mean + E_t/real(nsub, kind=rk)
      
    end do
    
  end subroutine brick_elastic_predictor
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.07.2026
  !
  !> Read the BRICK state from the state variable array (see module header for the layout).
  !> On the first call (istep == 1 .and. iinc == 1) the state is initialised to the virgin state:
  !> all strings slack, man and brick strains at zero, Gm at its upper bound Gm_max (no degradation
  !> recorded yet). An uninitialised state read back from the array (Gm < 1) is treated likewise.
  !
  !>### History
  !>* 01.07.2026, J. Machacek - Initial version
  !
  subroutine read_brick_state(statev, nstatev, mat, istep, iinc, Gm, sn, snb)
    implicit none
    
    integer, intent(in) :: nstatev
    real(rk), intent(in) :: statev(nstatev)
    type(material_properties_ty_), intent(in) :: mat
    integer, intent(in) :: istep
    integer, intent(in) :: iinc
    real(rk), intent(out) :: Gm                   ! stiffness ratio Gm
    real(rk), intent(out) :: sn(6)                ! man strain (tensorial shear components)
    real(rk), intent(out) :: snb(6,NBRICKS)       ! brick strains (tensorial shear components)
    
    integer(ik) :: jb, i0
    
    if (nstatev < NSTATEV_BRICKS) then
      error stop "hardening_soil_MN_bricks: nstatev < 73 (13 + 6*NBRICKS state variables required)"
    end if
    
    ! Initialise state variables
    if (istep == 1 .and. iinc == 1) then
      Gm = mat%Gm_max
      sn = 0.0_rk
      snb = 0.0_rk
      return
    end if
    
    Gm = statev(6)
    sn = statev(8:13)
    do jb = 1, NBRICKS
      i0 = 14 + 6*(jb-1)
      snb(:,jb) = statev(i0:i0+5)
    end do
    
    ! Gm >= 1 holds by construction; an uninitialised state (Gm < 1) is reset to the virgin state
    if (Gm < 1.0_rk) then
      Gm = mat%Gm_max
      sn = 0.0_rk
      snb = 0.0_rk
    end if
    
  end subroutine read_brick_state
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.07.2026
  !
  !> Commit the BRICK state to the state variable array (see module header for the layout).
  !
  !>### History
  !>* 01.07.2026, J. Machacek - Initial version
  !
  subroutine commit_brick_state(statev, nstatev, Gm, n_bricks, sn, snb)
    implicit none
    
    integer, intent(in) :: nstatev
    real(rk), intent(inout) :: statev(nstatev)
    real(rk), intent(in) :: Gm                    ! stiffness ratio Gm
    integer(ik), intent(in) :: n_bricks           ! number of active bricks
    real(rk), intent(in) :: sn(6)                 ! man strain (tensorial shear components)
    real(rk), intent(in) :: snb(6,NBRICKS)        ! brick strains (tensorial shear components)
    
    integer(ik) :: jb, i0
    
    statev(6) = Gm
    statev(7) = real(n_bricks, kind=rk)
    statev(8:13) = sn
    do jb = 1, NBRICKS
      i0 = 14 + 6*(jb-1)
      statev(i0:i0+5) = snb(:,jb)
    end do
    
  end subroutine commit_brick_state
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> Compute derivatives of the plastic potential and yield function for the MN cone 
  !> Original verison (DERIV) by Leonardo José Cocco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing)
  !>* 27.12.2025, J. Machacek - Simplification and speed-up (2-3x faster)
  !>* 03.03.2025, J. Machacek - Further simplification and some speed-up
  !>* 01.06.2026, J. Machacek - Interface: pass precomputed Rf_eta_phi instead of (sin_phi, Rf), remove dead Mc3 store
  !>* 20.07.2026, J. Machacek - Correct cone derivatives for engineering-shear Voigt coordinates
  !>* 06.11.2026, J. Machacek - q and its Hessian from the deviatoric stress components (round-off)
  !
  subroutine df_dg_cone(stress, ntens, m, m2, n, zeta, Rf_eta_phi, sin_psi_mob, Eur, Ei, chi, apex, gammapss)
    implicit none
  
    integer(ik), intent(in)  :: ntens
    real(rk), intent(in)  :: stress(ntens)
    real(rk), intent(in)  :: Rf_eta_phi, sin_psi_mob, Eur, Ei, chi, apex, gammapss
    real(rk), intent(out) :: m(ntens), m2(ntens,ntens), n(ntens), zeta
  
    ! Stress components
    real(rk) :: S1, S2, S3, S12, S13, S23
    real(rk) :: S12sq, S13sq, S23sq
    real(rk) :: D1, D2, D3                     ! deviatoric normal components
    real(rk) :: D1sq, D2sq, D3sq, D1D2, D2D3, D1D3
  
    ! Stress invariant building blocks
    real(rk) :: I1          ! = S1+S2+S3
    real(rk) :: qsq         ! = 3*J2 = q^2
    real(rk) :: q           ! = sqrt(qsq)
    real(rk) :: q3          ! = q^3
  
    ! Matsuoka-Nakai mapped quantities
    real(rk) :: sin_psi     ! = sin(psi_mob)
  
    ! Yield function intermediate quantities
    real(rk) :: Dphi        ! = 6*chi*pa + q 
    real(rk) :: G           ! = distance to failure
    real(rk) :: F           ! = (1/3)*G*Dphi/q − Rf_eta_phi
    real(rk) :: m_vol       ! volumetric part of plastic potential gradient
  
    ! Reciprocals and powers
    real(rk) :: inv_q, inv_q3         ! 1/q, 1/q^3
    real(rk) :: inv_Dphi, inv_Dphi2   ! 1/Dphi, 1/Dphi^2
    real(rk) :: inv_G, inv_G2         ! 1/G, 1/G^2
    real(rk) :: inv_Eur, inv_Ei       ! 1/Eur, 1/Ei
  
    ! Chain-rule subexpressions for dn/dsig
    real(rk) :: dDphi_iso   ! dDphi/dsig_ii contribution  = −2chi + I1/q  (isotropic part)
    real(rk) :: dG_iso      ! dG/dsig_ii (isotropic)
    real(rk) :: dG_dev      ! dG/d(deviatoric direction) = coefficient of −1.5*(Sj+Sk)/q
    real(rk) :: dF_iso      ! dF/dsig_ii (isotropic)
    real(rk) :: dF_dev      ! dF/d(deviatoric direction)
  
    ! Final assembled coefficients for n = n_iso*delta + n_dev*sig_off
    real(rk) :: n_iso       ! isotropic part of yield gradient
    real(rk) :: n_dev       ! deviatoric coefficient
     
    ! Stress components
    S1 = stress(1) ; S2 = stress(2) ; S3 = stress(3) ; S12 = stress(4)
    S13 = 0.0_rk ; S23 = 0.0_rk
    if (ntens == 6) then
      S13 = stress(5) ; S23 = stress(6)
    end if
    
    S12sq = S12*S12 ; S13sq = S13*S13 ; S23sq = S23*S23

    !
    ! Common invariants
    !
    
    I1 = S1 + S2 + S3
    
    ! q^2 and its Hessian m2 from the deviatoric components: computed from the absolute components, q^2 loses
    ! its digits by cancellation for nearly isotropic stress (q << |sigma|, e.g. near the apex for c > 0)
    D1 = S1 - I1/3.0_rk ; D2 = S2 - I1/3.0_rk ; D3 = S3 - I1/3.0_rk
    D1sq = D1*D1 ; D2sq = D2*D2 ; D3sq = D3*D3
    D1D2 = D1*D2 ; D2D3 = D2*D3 ; D1D3 = D1*D3
    
    qsq = 1.5_rk * (D1sq + D2sq + D3sq) + 3.0_rk * (S12sq + S13sq + S23sq)
    qsq = max( qsq , 1.0e-20_rk )
    q = sqrt(qsq)
    q3 = qsq * q
    inv_q = 1.0_rk / q
    inv_q3 = 1.0_rk / q3
    
    !
    ! Trigonometric and material quantities
    !
    
    sin_psi = sin_psi_mob
  
    !
    ! Plastic potential: m and m2
    ! g = q + M(psi_mob)*I1  ->  m = dg/dsig ; volumetric part m_vol uses sin(psi_mob) directly
    !
    
    m_vol = (-3.0_rk*I1 + I1*sin_psi - 2.0_rk*sin_psi*q) / (q * (-3.0_rk + sin_psi))
    m(1) = m_vol - 1.5_rk * inv_q * (S2 + S3)
    m(2) = m_vol - 1.5_rk * inv_q * (S1 + S3)
    m(3) = m_vol - 1.5_rk * inv_q * (S1 + S2)
    m(4) = 3.0_rk * inv_q * S12
    if (ntens == 6) then
      m(5) = 3.0_rk * inv_q * S13
      m(6) = 3.0_rk * inv_q * S23
    end if
    
    !
    ! m2: Hessian
    ! m2 = d^2g/dsig^2 = (3/2)*(I_dev/q − (9/4)*s⊗s/q^3)
    ! restrucutred as: m2(i,j) = (3/4)/q^3 * H(i,j) where H encodes the deviatoric projection
    ! (normal components D1, D2, D3 of the deviator).
    !
    
    m2(1,1) =  0.75_rk * inv_q3 * (-2.0_rk*D2D3 + 4.0_rk*S12sq + D2sq + D3sq + 4.0_rk*(S13sq + S23sq))
    m2(1,2) = -0.75_rk * inv_q3 * (D1D2 - D1D3 - D2D3 + 2.0_rk*S12sq + D3sq + 2.0_rk*(S13sq + S23sq))
    m2(1,3) =  0.75_rk * inv_q3 * (D1D2 - D1D3 + D2D3 - 2.0_rk*S12sq - D2sq - 2.0_rk*(S13sq + S23sq))
    m2(1,4) = -1.5_rk * inv_q3 * (2.0_rk*D1 - D2 - D3) * S12
    
    m2(2,1) = m2(1,2)
    m2(2,2) =  0.75_rk * inv_q3 * (-2.0_rk*D1D3 + 4.0_rk*S12sq + D1sq + D3sq + 4.0_rk*(S13sq + S23sq))
    m2(2,3) = -0.75_rk * inv_q3 * (-D1D2 - D1D3 + D2D3 + 2.0_rk*S12sq + D1sq + 2.0_rk*(S13sq + S23sq))
    m2(2,4) =  1.5_rk * inv_q3 * (D1 - 2.0_rk*D2 + D3) * S12
    
    m2(3,1) = m2(1,3)
    m2(3,2) = m2(2,3)
    m2(3,3) =  0.75_rk * inv_q3 * (-2.0_rk*D1D2 + 4.0_rk*S12sq + D1sq + D2sq + 4.0_rk*(S13sq + S23sq))
    m2(3,4) =  1.5_rk * inv_q3 * (D1 + D2 - 2.0_rk*D3) * S12
    
    m2(4,1) = m2(1,4) ; m2(4,2) = m2(2,4) ; m2(4,3) = m2(3,4)
    m2(4,4) = 3.0_rk*inv_q - 9.0_rk*S12sq*inv_q3
  
    if (ntens == 6) then
      m2(1,5) = -1.5_rk * inv_q3 * (2.0_rk*D1 - D2 - D3) * S13
      m2(1,6) = -1.5_rk * inv_q3 * (2.0_rk*D1 - D2 - D3) * S23
      m2(2,5) =  1.5_rk * inv_q3 * (D1 - 2.0_rk*D2 + D3) * S13
      m2(2,6) =  1.5_rk * inv_q3 * (D1 - 2.0_rk*D2 + D3) * S23
      m2(3,5) =  1.5_rk * inv_q3 * (D1 + D2 - 2.0_rk*D3) * S13
      m2(3,6) =  1.5_rk * inv_q3 * (D1 + D2 - 2.0_rk*D3) * S23
      m2(5,1) = m2(1,5) ; m2(5,2) = m2(2,5) ; m2(5,3) = m2(3,5)
      m2(6,1) = m2(1,6) ; m2(6,2) = m2(2,6) ; m2(6,3) = m2(3,6)
      m2(4,5) = -9.0_rk * inv_q3 * S12 * S13
      m2(4,6) = -9.0_rk * inv_q3 * S12 * S23
      m2(5,4) = m2(4,5) ; m2(6,4) = m2(4,6)
      m2(5,5) = 3.0_rk*inv_q - 9.0_rk*S13sq*inv_q3
      m2(5,6) = -9.0_rk * inv_q3 * S13 * S23
      m2(6,5) = m2(5,6)
      m2(6,6) = 3.0_rk*inv_q - 9.0_rk*S23sq*inv_q3
    end if
  
    ! 
    ! Yield function gradient: n
    !
  
    ! Precompute reciprocals
    inv_Ei = 1.0_rk / Ei
    inv_Eur = 1.0_rk / Eur
  
    Dphi = 6.0_rk * chi * (-I1 / 3.0_rk + apex) + q
    if (Dphi <= 1.0e-8_rk) Dphi = 1.0e-8_rk
    inv_Dphi = 1.0_rk / Dphi
    inv_Dphi2 = inv_Dphi * inv_Dphi
  
    G = 1.0_rk - 3.0_rk * q * inv_Dphi
    if (G <= 1.0e-8_rk) G = 1.0e-8_rk
    inv_G  = 1.0_rk / G
    inv_G2 = inv_G * inv_G
    F = (1.0_rk / 3.0_rk) * G * inv_q * Dphi - Rf_eta_phi
  
    dDphi_iso = -2.0_rk * chi + I1 * inv_q
  
    dG_iso = -3.0_rk * inv_q * inv_Dphi * I1 +  3.0_rk * q * inv_Dphi2 * dDphi_iso
    dG_dev = 4.5_rk * inv_q * inv_Dphi - 4.5_rk * inv_Dphi2
  
    ! dF/dsig_ii|_iso: from the CAS form
    dF_iso = (1.0_rk/3.0_rk) * ( dG_iso * Dphi * inv_q - G * Dphi * I1 * inv_q3 + G * dDphi_iso * inv_q )
  
    ! dF/d(deviatoric part): coefficient of (Sj+Sk)
    dF_dev = (1.0_rk/3.0_rk) * dG_dev * Dphi * inv_q + 0.5_rk * G * (Dphi * inv_q3 - 1.0_rk / qsq)
  
    ! Assemble n_iso and n_dev

    n_iso = 1.5_rk * inv_q * inv_Ei * I1 - 9.0_rk * I1 * F * inv_Eur * inv_G * inv_Dphi &               
            - 4.5_rk * qsq * inv_Eur * dF_iso * inv_G * inv_Dphi + 4.5_rk * qsq * inv_Eur * F * inv_G2 * inv_Dphi * dG_iso &    
            + 4.5_rk * qsq * inv_Eur * F * inv_G * inv_Dphi2 * dDphi_iso &
            - 3.0_rk * gammapss * dF_iso * q * inv_G * inv_Dphi &
            + 3.0_rk * gammapss * F * q * inv_G2 * inv_Dphi * dG_iso - 3.0_rk * gammapss * F * inv_q * inv_G * inv_Dphi * I1 &      
            + 3.0_rk * gammapss * F * q * inv_G * inv_Dphi2 * dDphi_iso    
  
    ! n_dev: coefficient of (S2+S3), (S1+S3), (S1+S2), or −S12
    n_dev = -9.0_rk / 4.0_rk * inv_q * inv_Ei + 27.0_rk / 2.0_rk * inv_Eur * F * inv_G * inv_Dphi &        
            - 4.5_rk * qsq * inv_Eur * dF_dev * inv_G * inv_Dphi + 4.5_rk * qsq * inv_Eur * F * inv_G2 * inv_Dphi * dG_dev &  
            - 27.0_rk / 4.0_rk * q * inv_Eur * F * inv_G * inv_Dphi2 - 3.0_rk * gammapss * dF_dev * q * inv_G * inv_Dphi &        
            + 3.0_rk * gammapss * F * q * inv_G2 * inv_Dphi * dG_dev + 4.5_rk * gammapss * F * inv_q * inv_G * inv_Dphi &         
            - 4.5_rk * gammapss * F * inv_G * inv_Dphi2                  
  
    ! Assemble n vector
    n(1) = n_iso + n_dev * (S2 + S3)
    n(2) = n_iso + n_dev * (S1 + S3)
    n(3) = n_iso + n_dev * (S1 + S2)
    n(4) = -2.0_rk * n_dev * S12
    if (ntens == 6) then
      n(5) = -2.0_rk * n_dev * S13
      n(6) = -2.0_rk * n_dev * S23
    end if
  
    ! 
    ! Hardening derivative: zeta
    ! 
  
    zeta = -3.0_rk * F * q * inv_G * inv_Dphi
  
  end subroutine df_dg_cone


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 10.11.2026
  !
  !> Derivatives of plastic potential and yield function of the cone at a stress state for the Newton iterations
  !> of the return mappings: df_dg_cone with the moduli Ei, Eur of this state (cone_moduli), completed by the
  !> terms which df_dg_cone does not contain:
  !> ... gradient n of fs: stress dependence of the moduli through the minor principal stress sigma3,
  !>     dfs/dsigma3 = -m/(sigma3 + apex) (3/2 q/Ei + 3/2 q/Eur zeta), with dsigma3/dsigma of cone_moduli
  !> ... Hessian m2 of the plastic potential: stress dependence of the mobilised dilatancy angle in the
  !>     volumetric part c = 2 sin(psi_mob)/(3 - sin(psi_mob)) of the flow direction m = dq/dsigma + c 1
  !>     (mob_dilatancy_angle_derivatives, chi constant)
  !
  !>### History
  !>* 10.11.2026, J. Machacek - Initial version
  !
  subroutine cone_derivatives(stress, ntens, mat, chi, Mcs, sin_psi_mob, gammapss, Ei, Eur, sigma3, dsigma3, &
                              m, m2, n, zeta)
    use compatibility_numgeo_, only: roscoe_pq_voigt
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: Mcs
    real(rk), intent(in) :: sin_psi_mob
    real(rk), intent(in) :: gammapss
    real(rk), intent(in) :: Ei                 ! moduli of the stress state, sigma3 and its derivative (cone_moduli)
    real(rk), intent(in) :: Eur
    real(rk), intent(in) :: sigma3
    real(rk), intent(in) :: dsigma3(ntens)
    real(rk), intent(out) :: m(ntens)
    real(rk), intent(out) :: m2(ntens,ntens)
    real(rk), intent(out) :: n(ntens)
    real(rk), intent(out) :: zeta

    real(rk) :: p, q, dpsi_dp, dpsi_dq, c, dc, dm_vol(ntens)
    integer(ik) :: i

    call df_dg_cone(stress, ntens, m, m2, n, zeta, mat%Rf_eta_phi, sin_psi_mob, Eur, Ei, chi, mat%apex, gammapss)

    call roscoe_pq_voigt(ntens,stress,p,q)

    ! stress dependence of the moduli
    n = n - mat%m/(sigma3 + mat%apex) * (1.5_rk*q/Ei + 1.5_rk*q/Eur*zeta) * dsigma3

    ! stress dependence of the mobilised dilatancy angle: dq/dsigma is the deviatoric part of m, dp/dsigma = -1/3
    ! for the normal components
    call mob_dilatancy_angle_derivatives(p, q, chi, mat%apex, mat%sin_phi_cs, Mcs, mat%dilatancy_cutoff, dpsi_dp, &
                                         dpsi_dq)

    c  = 2.0_rk*sin_psi_mob/(3.0_rk - sin_psi_mob)
    dc = 6.0_rk/(3.0_rk - sin_psi_mob)**2

    dm_vol = dc*dpsi_dq*m
    dm_vol(1:3) = dm_vol(1:3) - dc*dpsi_dq*c - dc*dpsi_dp/3.0_rk

    do i = 1, 3
      m2(i,:) = m2(i,:) + dm_vol
    end do

  end subroutine cone_derivatives
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> Dompute derivatives of the plastic potential and yield function for the cap 
  !> Original verison (DERIV1) by Leonardo José Docco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing, speed-up)
  !>* 03.03.2025, J. Machacek - Fix bug of missing coupling terms in m2, further simplification
  !>* 01.06.2026, J. Machacek - Interface: pass precomputed apex instead of (c, phi) - removes two dtan per call
  !                           - rename local scalar D -> coef3
  !>* 20.07.2026, J. Machacek - Correct cap derivatives for engineering-shear Voigt coordinates
  !>* 18.11.2026, J. Machacek - Cap centred at the origin: derivatives without apex; no contribution of a tensile mean stress
  ! 
  subroutine df_dg_cap(stress, ntens, w, w2, u, zetac, chi, alpha, pp)
    implicit none
  
    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens)
    real(rk), intent(in) :: chi
    real(rk), intent(in) :: alpha
    real(rk), intent(in) :: pp
    real(rk), intent(out) :: w(ntens)
    real(rk), intent(out) :: w2(ntens,ntens)
    real(rk), intent(out) :: u(ntens)
    real(rk), intent(out) :: zetac
    
    real(rk) :: A, B, coef3, H2, inv, trace

    ! initialise
    w = 0.0_rk ; w2 = 0.0_rk ; u = 0.0_rk ; zetac = 0.0_rk
    
    ! Only ntens = 4 or 6 supported currently
    if (ntens /= 4 .and. ntens /= 6) return

    !
    ! Precompute constants
    !
    
    H2 = (chi * alpha) * (chi * alpha)
    
    ! Basic safety: if chi*alpha is (near) zero, derivatives are undefined
    if (H2 <= tiny(1.0_rk)) return
    
    inv = 1.0_rk / H2                           ! 1/(chi^2 * alpha^2)
    coef3 = 3.0_rk * inv                        ! 3/(chi^2 * alpha^2)
    ! q**2/(chi*alpha)**2 gives 2/(chi^2 * alpha^2), <p>**2 with the mean stress p = -trace/3 gives 2/9 in
    ! compression (together 2/9*(9+chi^2*alpha^2)/(chi^2*alpha^2)) and nothing for a tensile mean stress
    trace = sum(stress(1:3))
    if (trace < 0.0_rk) then
      B = (2.0_rk/9.0_rk) * (9.0_rk + H2) * inv
    else
      B = 2.0_rk * inv
    end if
    
    A = B * trace
    
    !
    ! First derivatives
    !
    
    w(1) = A - coef3 * (stress(2) + stress(3))
    w(2) = A - coef3 * (stress(1) + stress(3))
    w(3) = A - coef3 * (stress(1) + stress(2))
    w(4) = 2.0_rk * coef3 * stress(4)
    if (ntens == 6) then
      w(5) = 2.0_rk * coef3 * stress(5)
      w(6) = 2.0_rk * coef3 * stress(6)
    end if
    
    u = w
    
    ! Derivative w.r.t. state variable
    zetac = -2.0_rk * pp

    !
    ! Second derivatives (Hessian)
    !
    
    ! Normal block
    w2(1,1) = B ; w2(2,2) = B ; w2(3,3) = B
    
    ! coupling terms
    w2(1,2) = B - coef3 ; w2(2,1) = w2(1,2)
    w2(1,3) = B - coef3 ; w2(3,1) = w2(1,3)
    w2(2,3) = B - coef3 ; w2(3,2) = w2(2,3)

    ! Shear diagonal
    w2(4,4) = 2.0_rk * coef3
    if (ntens == 6) then
      w2(5,5) = 2.0_rk * coef3 ; w2(6,6) = 2.0_rk * coef3
    end if

  end subroutine df_dg_cap
  
  
  !  
  ! Code for optimisation of "internal" parameters alpha and Hpp
  !
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> This subroutine determines the cap parameters alpha and Hpp such that the
  !> Hardening Soil model reproduces the target oedometric stiffness (Eoedref)
  !> and lateral earth pressure coefficient (K0nc). A globalised Newton method
  !> with an Armijo backtracking line search solves the nonlinear system.
  !> Positive alpha and Hpp are enforced through logarithmic parameters.
  !>
  !> The iteration continues until both relative residuals fall below the
  !> specified tolerance (1e-6). The Jacobian is recomputed at every accepted
  !> iterate by central differences in logarithmic parameter space. A bounded
  !> logarithmic step and a steepest-descent fallback safeguard the iteration.
  !
  !> Original version (OPTIM) by Leonardo José Cocco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing)
  !>* 28.12.2025, J. Machacek - Full Newton-Raphson, relative errors, Cramer solve, remove common block
  !>* 01.06.2026, J. Machacek - Convergence now requires BOTH residuals (.and.); corrected stale modified-Newton doc
  !>* 08.06.2026, J. Machacek - Return abs(alpha) since only alpha^2 appears in any equation; its sign has no effect
  !>* 01.07.2026, J. Machacek - Renamed for the HS-Brick module; calibrated with the base HS response (H_i = 1)
  !>* 23.08.2026, J. Machacek - Optional CSV convergence history; globalised Newton iteration (Armijo line search, scaled residuals, logarithmic parameters)
  !>* 03.11.2026, J. Machacek - Report the reachable limits of Eoedref and K0nc if the iteration stagnates
  !>* 14.11.2026, J. Machacek - Optional result found: a failed determination is returned instead of stopping the analysis
  !
  subroutine optimize_hs_bricks_internal_constants(props, nprops, history_file, found)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer, intent(in) :: nprops
    real(rk), intent(inout) :: props(nprops)
    character(len=*), intent(in), optional :: history_file
    logical, intent(out), optional :: found   ! if present: a failed determination returns found = .false.
                                              ! instead of stopping the analysis with its diagnosis

    type(material_properties_ty_) :: mat

    real(rk), parameter :: TOL = 1.0e-6_rk
    real(rk), parameter :: STRESS_MIN = 1.0e-4_rk
    real(rk), parameter :: MAX_LOG_STEP = log(10.0_rk)
    integer, parameter :: MAXITER = 200

    real(rk) :: jacobian(2,2)
    real(rk) :: delta_log_X(2)
    real(rk) :: residual(2), residual_trial(2)
    real(rk) :: scaled_residual(2), scaled_residual_trial(2)
    real(rk) :: relative_error(2)
    real(rk) :: FVEC(2), FVEC_trial(2)
    real(rk) :: X(2), X_trial(2), X_reference(2)
    real(rk) :: log_X(2), log_X_trial(2)
    real(rk) :: merit, merit_trial
    real(rk) :: error_measure
    real(rk) :: step_length
    real(rk) :: directional_derivative
    integer :: iiter, backtracks
    integer :: history_unit, history_iostat
    character(len=512) :: history_iomsg
    logical :: write_history, valid, jacobian_valid
    logical :: solved, accepted, converged, newton_direction

    call mat%collect(props, nprops)

    ! Logarithmic, dimensionless variables guarantee alpha > 0 and Hpp > 0 and
    ! avoid the large difference in magnitude between both calibration parameters.
    X_reference = [1.0_rk, mat%Eoed]
    log_X = [log(1.20_rk), log(2.0_rk)]
    call calibration_parameters_from_log(log_X, X_reference, X, valid)
    if (.not. valid) then
      if (present(found)) then
        found = .false.
        return
      end if
      error stop 'optimize_hs_bricks_internal_constants: invalid initial parameter vector'
    end if

    call evaluate_calibration_state(mat, X, FVEC, residual, scaled_residual, merit, STRESS_MIN, valid)
    if (.not. valid) then
      if (present(found)) then
        found = .false.
        return
      end if
      error stop 'optimize_hs_bricks_internal_constants: invalid objective at initial parameter vector'
    end if

    relative_error = abs(scaled_residual)
    error_measure = maxval(relative_error)
    converged = error_measure <= TOL

    history_unit = 0
    write_history = present(history_file)
    if (write_history) then
      if (len_trim(history_file) == 0) then
        error stop 'optimize_hs_bricks_internal_constants: history_file must not be empty'
      end if

      open(newunit=history_unit, file=trim(history_file), status='replace', action='write', &
           form='formatted', iostat=history_iostat, iomsg=history_iomsg)
      if (history_iostat /= 0) then
        write(*,'(a)') 'optimize_hs_bricks_internal_constants: could not open convergence-history file'
        write(*,'(a)') '  file: '//trim(history_file)
        write(*,'(a)') '  reason: '//trim(history_iomsg)
        error stop
      end if

      write(history_unit,'(a)') &
        'iteration,residual_Eoed,residual_K0,relative_error_Eoed,relative_error_K0,'// &
        'error_measure,tolerance,alpha,Hpp,merit_function,step_length,backtracks'
      call write_calibration_history_record(history_unit, 0, residual, relative_error, error_measure, &
                                            TOL, X, merit, 0.0_rk, 0)
    end if

    newton_loop: do iiter = 1, MAXITER
      if (converged) exit newton_loop

      call calibration_jacobian_log(mat, log_X, X_reference, jacobian, STRESS_MIN, jacobian_valid)
      if (.not. jacobian_valid) then
        call close_calibration_history(write_history, history_unit)
        if (present(found)) then
          found = .false.
          return
        end if
        error stop 'optimize_hs_bricks_internal_constants: failed to evaluate a finite Jacobian'
      end if

      call solve_calibration_system(jacobian, scaled_residual, delta_log_X, solved)
      newton_direction = solved

      if (solved) then
        directional_derivative = -dot_product(scaled_residual, matmul(jacobian, delta_log_X))
        newton_direction = ieee_is_finite(directional_derivative) .and. &
                           directional_derivative < 0.0_rk
      end if

      if (.not. newton_direction) then
        delta_log_X = matmul(transpose(jacobian), scaled_residual)
      end if

      call limit_calibration_direction(delta_log_X, MAX_LOG_STEP, valid)
      if (.not. valid) then
        call close_calibration_history(write_history, history_unit)
        if (present(found)) then
          found = .false.
          return
        end if
        write(*,'(a)') 'optimize_hs_bricks_internal_constants: no usable search direction'
        call diagnose_calibration_target(mat, STRESS_MIN, 'optimize_hs_bricks_internal_constants')
        error stop
      end if

      directional_derivative = -dot_product(scaled_residual, matmul(jacobian, delta_log_X))
      if (.not. ieee_is_finite(directional_derivative) .or. directional_derivative >= 0.0_rk) then
        call close_calibration_history(write_history, history_unit)
        if (present(found)) then
          found = .false.
          return
        end if
        write(*,'(a)') 'optimize_hs_bricks_internal_constants: search direction is not a descent direction'
        call diagnose_calibration_target(mat, STRESS_MIN, 'optimize_hs_bricks_internal_constants')
        error stop
      end if

      call calibration_line_search(mat, log_X, X_reference, delta_log_X, directional_derivative, &
                                   merit, STRESS_MIN, log_X_trial, X_trial, FVEC_trial, &
                                   residual_trial, scaled_residual_trial, merit_trial, step_length, &
                                   backtracks, accepted)

      ! If a valid Newton direction cannot be globalised, retry once with the
      ! negative gradient of the scaled least-squares merit function.
      if (.not. accepted .and. newton_direction) then
        delta_log_X = matmul(transpose(jacobian), scaled_residual)
        call limit_calibration_direction(delta_log_X, MAX_LOG_STEP, valid)

        if (valid) then
          directional_derivative = -dot_product(scaled_residual, matmul(jacobian, delta_log_X))
          valid = ieee_is_finite(directional_derivative) .and. directional_derivative < 0.0_rk
        end if

        if (valid) then
          call calibration_line_search(mat, log_X, X_reference, delta_log_X, &
                                       directional_derivative, merit, STRESS_MIN, log_X_trial, &
                                       X_trial, FVEC_trial, residual_trial, scaled_residual_trial, &
                                       merit_trial, step_length, backtracks, accepted)
        end if
      end if

      if (.not. accepted) then
        call close_calibration_history(write_history, history_unit)
        if (present(found)) then
          found = .false.
          return
        end if
        write(*,'(a,i0)') 'optimize_hs_bricks_internal_constants: line search failed at iteration ', iiter
        write(*,'(a,es16.8)') '  current maximum relative residual = ', error_measure
        write(*,'(a,2es16.8)') '  current alpha, Hpp = ', X(1), X(2)
        call diagnose_calibration_target(mat, STRESS_MIN, 'optimize_hs_bricks_internal_constants')
        error stop
      end if

      log_X = log_X_trial
      X = X_trial
      FVEC = FVEC_trial
      residual = residual_trial
      scaled_residual = scaled_residual_trial
      merit = merit_trial

      relative_error = abs(scaled_residual)
      error_measure = maxval(relative_error)
      converged = error_measure <= TOL

      if (write_history) then
        call write_calibration_history_record(history_unit, iiter, residual, relative_error, &
                                              error_measure, TOL, X, merit, step_length, backtracks)
      end if
    end do newton_loop

    call close_calibration_history(write_history, history_unit)

    if (.not. converged) then
      if (present(found)) then
        found = .false.
        return
      end if
      write(*,'(a,i0)') 'optimize_hs_bricks_internal_constants: no convergence after ', MAXITER
      write(*,'(a,es16.8)') '  maximum relative residual = ', error_measure
      write(*,'(a,2es16.8)') '  final alpha, Hpp = ', X(1), X(2)
      call diagnose_calibration_target(mat, STRESS_MIN, 'optimize_hs_bricks_internal_constants')
      error stop
    end if

    props(13) = X(1)
    props(14) = X(2)
    if (present(found)) found = .true.

  end subroutine optimize_hs_bricks_internal_constants

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.11.2026
  !
  !> Determines the initial stiffness Eiref (props(12)) such that the secant modulus E50 of a simulated drained
  !> triaxial compression test at sigma3 = pref (simulate_triaxial_E50) equals E50ref (props(1)); called if
  !> Eiref = 0 is given. With calibrate_cap, alpha and Hpp are determined for every trial value of Eiref
  !> (optimize_hs_bricks_internal_constants), so that E50ref, Eoedref and K0nc are reproduced together; otherwise
  !> the given alpha and Hpp are kept.
  !> E50ref refers, as Eoedref and K0nc, to the response without small-strain stiffness (G0 = Gur).
  !> The simulated E50 increases with Eiref. The root of ln(E50/E50ref) in ln(Eiref) is bracketed in steps of a
  !> factor of 1.25, starting from the value of the hyperbola without cap, 2 E50ref/(2 - Rf), and then found with
  !> the Illinois variant of the regula falsi (relative difference of E50 to E50ref below 1e-6). Trial values for
  !> which the test cannot be evaluated (e.g. alpha and Hpp cannot be determined) are skipped as long as no end of
  !> the bracket is known. The search towards larger values ends when the simulated E50 no longer increases with
  !> Eiref while it is still smaller than E50ref. The analysis stops with a message if no bracket is found or if
  !> a trial value inside the bracket cannot be evaluated.
  !
  !>### History
  !>* 14.11.2026, J. Machacek - Initial version
  !>* 18.11.2026, J. Machacek - Search towards larger values ended when the simulated E50 no longer increases with Eiref
  !
  subroutine optimize_hs_bricks_initial_stiffness(props, nprops, calibrate_cap)
    implicit none

    integer, intent(in) :: nprops
    real(rk), intent(inout) :: props(nprops)
    logical, intent(in) :: calibrate_cap   ! alpha and Hpp are determined as well

    real(rk), parameter :: TOL = 1.0e-6_rk           ! relative difference of the simulated E50 to E50ref
    real(rk), parameter :: LOG_STEP = log(1.25_rk)   ! step of the bracket search in ln(Eiref)
    integer, parameter :: MAX_BRACKET = 40
    integer, parameter :: MAXITER = 100

    real(rk) :: props_trial(nprops), props_found(nprops)
    real(rk) :: E50ref, Rf, x, r, xa, ra, xb, rb, E50
    logical :: valid, have_a, have_b, converged, saturated
    integer :: i, side

    E50ref = props(1)
    Rf = props(11)
    if (.not. (E50ref > 0.0_rk)) then
      error stop 'optimize_hs_bricks_initial_stiffness: E50ref (props(1)) must be positive to determine Eiref'
    end if
    if (.not. (Rf < 2.0_rk)) then
      error stop 'optimize_hs_bricks_initial_stiffness: Rf (props(11)) must be smaller than 2 to determine Eiref'
    end if
    if (.not. calibrate_cap) then
      if (.not. (props(13) > 0.0_rk .and. props(14) > 0.0_rk)) then
        error stop 'optimize_hs_bricks_initial_stiffness: alpha (props(13)) and Hpp (props(14)) must both be positive, or both zero'
      end if
    end if

    ! bracket of the root: a with E50 < E50ref, b with E50 >= E50ref
    x = log(2.0_rk*E50ref/(2.0_rk - Rf))
    E50 = 0.0_rk
    have_a = .false.
    have_b = .false.
    saturated = .false.
    do i = 1, MAX_BRACKET
      call triaxial_E50_residual(props, nprops, calibrate_cap, x, props_trial, E50, r, valid)
      if (.not. valid) then
        if (have_a .or. have_b) exit
        x = x + LOG_STEP
      else if (r < 0.0_rk) then
        ! search towards larger values: the simulated E50 no longer increases with Eiref, so that no larger
        ! value reproduces E50ref
        if (have_a .and. .not. have_b) then
          if (r <= ra) then
            saturated = .true.
            exit
          end if
        end if
        xa = x ; ra = r ; have_a = .true.
        if (have_b) exit
        x = x + LOG_STEP
      else
        xb = x ; rb = r ; have_b = .true.
        if (have_a) exit
        x = x - LOG_STEP
      end if
    end do

    if (.not. (have_a .and. have_b)) then
      write(*,'(a)') 'optimize_hs_bricks_initial_stiffness: Eiref cannot be determined, no value of Eiref reproduces E50ref'
      write(*,'(a,es16.8)') '  E50ref                         = ', E50ref
      write(*,'(a,es16.8)') '  last trial value of Eiref      = ', exp(x)
      if (valid) then
        write(*,'(a,es16.8)') '  simulated E50 for this value   = ', E50
        if (saturated) write(*,'(a)') '  The simulated E50 does not increase with Eiref beyond this value.'
      else
        write(*,'(a)') '  the triaxial test could not be simulated for this value'
      end if
      write(*,'(a)') '  Give Eiref (and alpha, Hpp) explicitly or change E50ref, Eoedref, K0nc.'
      error stop
    end if

    ! Illinois variant of the regula falsi
    converged = abs(rb) <= TOL
    if (converged) props_found = props_trial
    side = 0
    do i = 1, MAXITER
      if (converged) exit
      x = xb - rb*(xb - xa)/(rb - ra)
      call triaxial_E50_residual(props, nprops, calibrate_cap, x, props_trial, E50, r, valid)
      if (.not. valid) then
        write(*,'(a)') 'optimize_hs_bricks_initial_stiffness: the triaxial test could not be simulated'
        write(*,'(a,es16.8)') '  trial value of Eiref = ', exp(x)
        error stop
      end if
      if (abs(r) <= TOL) then
        converged = .true.
        props_found = props_trial
      else if (r < 0.0_rk) then
        xa = x ; ra = r
        if (side == -1) rb = 0.5_rk*rb
        side = -1
      else
        xb = x ; rb = r
        if (side == 1) ra = 0.5_rk*ra
        side = 1
      end if
    end do

    if (.not. converged) then
      write(*,'(a,i0)') 'optimize_hs_bricks_initial_stiffness: no convergence after ', MAXITER
      write(*,'(a,2es16.8)') '  bracket of Eiref       = ', exp(xa), exp(xb)
      write(*,'(a,es16.8)') '  last simulated E50     = ', E50
      error stop
    end if

    props = props_found

  end subroutine optimize_hs_bricks_initial_stiffness


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.11.2026
  !
  !> Residual res = ln(E50/E50ref) of the simulated drained triaxial test (simulate_triaxial_E50) for the trial
  !> value Eiref = exp(x_trial). props_trial returns the constants of the test: props with this Eiref and, with
  !> calibrate_cap, with alpha and Hpp determined for it. ok is false if alpha and Hpp cannot be determined or the
  !> test cannot be simulated.
  !
  !>### History
  !>* 14.11.2026, J. Machacek - Initial version
  !
  subroutine triaxial_E50_residual(props, nprops, calibrate_cap, x_trial, props_trial, E50, res, ok)
    implicit none

    integer, intent(in) :: nprops
    real(rk), intent(in) :: props(nprops)
    logical, intent(in) :: calibrate_cap
    real(rk), intent(in) :: x_trial
    real(rk), intent(out) :: props_trial(nprops)
    real(rk), intent(out) :: E50
    real(rk), intent(out) :: res
    logical, intent(out) :: ok

    res = 0.0_rk
    E50 = 0.0_rk
    props_trial = props
    props_trial(12) = exp(x_trial)
    if (calibrate_cap) then
      call optimize_hs_bricks_internal_constants(props_trial, nprops, found=ok)
      if (.not. ok) return
    end if
    call simulate_triaxial_E50(props_trial, nprops, E50, ok)
    if (ok) res = log(E50/props(1))

  end subroutine triaxial_E50_residual


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.11.2026
  !
  !> Secant modulus E50 of a simulated drained triaxial compression test: axial compression at the constant
  !> lateral stress sigma3 = pref from the isotropic stress pref, normally consolidated (cone and cap through the
  !> start stress, initial_hardening). E50 = (qf/2)/eps_axial at half of the strength of triaxial compression,
  !> qf = 2 sin(phi)/(1 - sin(phi)) (pref + c cot(phi)), with the axial strain interpolated linearly between the
  !> two increments around qf/2.
  !> The test is integrated with the stress update of the model (integrate_increment) with NINC axial strain
  !> increments per axial strain 0.5 qf/E50ref. The lateral strain increment follows from the lateral stress by a
  !> Newton iteration with a finite-difference derivative.
  !> The test is simulated without small-strain stiffness (G0ref = Gur_ref, i.e. H_i = 1), as the oedometer test of
  !> the determination of alpha and Hpp.
  !> valid is false if the stress update requests a cutback, if the Newton iteration does not converge or if
  !> qf/2 is not reached within MAX_INC increments.
  !
  !>### History
  !>* 14.11.2026, J. Machacek - Initial version
  !
  subroutine simulate_triaxial_E50(props, nprops, E50, valid)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer, intent(in) :: nprops
    real(rk), intent(in) :: props(nprops)
    real(rk), intent(out) :: E50
    logical, intent(out) :: valid

    integer, parameter :: NINC = 2000              ! increments per axial strain 0.5 qf/E50ref
    integer, parameter :: MAX_INC = 100*NINC
    integer, parameter :: MAXITER = 50
    integer, parameter :: NSV = NSTATEV_BRICKS
    real(rk), parameter :: TOL = 1.0e-10_rk        ! lateral stress relative to pref
    real(rk), parameter :: PERTURBATION = 1.0e-4_rk ! of the lateral strain increment relative to the axial one

    type(material_properties_ty_) :: mat
    real(rk) :: props_sim(nprops)
    real(rk) :: stress(4), stress0(4), stress_trial(4), statev(NSV), statev0(NSV), statev_trial(NSV)
    real(rk) :: dds_dde(4,4), dstrain(4)
    real(rk) :: sigma_r, qf, deps_a, deps_r, h, g, g_pert, dg, eps_a, eps_a0, q, q0
    logical :: ok, converged
    integer :: iinc, iiter

    valid = .false.
    E50 = 0.0_rk

    call mat%collect(props, nprops)
    props_sim = props
    props_sim(16) = mat%Gur_ref

    sigma_r = -mat%pref
    qf = 2.0_rk*mat%sin_phi/(1.0_rk - mat%sin_phi)*(mat%pref + mat%apex)
    deps_a = -0.5_rk*qf/mat%E50/real(NINC, kind=rk)
    h = PERTURBATION*abs(deps_a)

    stress = [sigma_r, sigma_r, sigma_r, 0.0_rk]
    statev = 0.0_rk
    eps_a = 0.0_rk
    q = 0.0_rk
    deps_r = -mat%nu*deps_a

    do iinc = 1, MAX_INC

      stress0 = stress
      statev0 = statev
      eps_a0 = eps_a
      q0 = q

      ! lateral strain increment for which the lateral stress stays at sigma_r
      converged = .false.
      do iiter = 1, MAXITER
        call lateral_stress(deps_r + h, g_pert, ok)
        if (.not. ok) return
        call lateral_stress(deps_r, g, ok)
        if (.not. ok) return
        if (abs(g) <= TOL*mat%pref) then
          converged = .true.
          exit
        end if
        dg = (g_pert - g)/h
        if (.not. ieee_is_finite(dg) .or. dg == 0.0_rk) return
        deps_r = deps_r - g/dg
      end do
      if (.not. converged) return

      ! state of the converged increment (last call of lateral_stress)
      stress = stress_trial
      statev = statev_trial
      eps_a = eps_a0 + deps_a
      q = stress(1) - stress(2)

      if (q >= 0.5_rk*qf) then
        eps_a = eps_a0 + (0.5_rk*qf - q0)/(q - q0)*deps_a
        E50 = 0.5_rk*qf/abs(eps_a)
        valid = ieee_is_finite(E50) .and. E50 > 0.0_rk
        return
      end if

    end do

  contains

    ! lateral stress minus sigma_r after the increment with the lateral strain increment de_r, from the state at
    ! the start of the increment; the end state is left in stress_trial, statev_trial
    subroutine lateral_stress(de_r, res, success)
      real(rk), intent(in) :: de_r
      real(rk), intent(out) :: res
      logical, intent(out) :: success

      logical :: request_cutback, plastic
      real(rk) :: E_mean

      stress_trial = stress0
      statev_trial = statev0
      dstrain = [de_r, deps_a, de_r, 0.0_rk]
      request_cutback = .false.
      call integrate_increment(stress_trial,statev_trial,dds_dde,dstrain,0.0_rk,1.0_rk,4,NSV,props_sim,nprops,1,iinc, &
                               request_cutback,plastic,E_mean,0.0_rk)
      success = .not. request_cutback
      if (success) success = all(ieee_is_finite(stress_trial))
      res = stress_trial(1) - sigma_r

    end subroutine lateral_stress

  end subroutine simulate_triaxial_E50


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Convert logarithmic dimensionless calibration variables to alpha and Hpp.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine calibration_parameters_from_log(log_X, X_reference, X, valid)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    real(rk), intent(in) :: log_X(2)
    real(rk), intent(in) :: X_reference(2)
    real(rk), intent(out) :: X(2)
    logical, intent(out) :: valid

    real(rk) :: upper_log(2), lower_log(2)

    X = 0.0_rk
    valid = all(ieee_is_finite(log_X)) .and. all(X_reference > 0.0_rk) .and. &
            all(ieee_is_finite(X_reference))
    if (.not. valid) return

    upper_log = log(huge(1.0_rk)) - log(X_reference)
    lower_log = log(tiny(1.0_rk)) - log(X_reference)
    valid = all(log_X < upper_log) .and. all(log_X > lower_log)
    if (.not. valid) return

    X = X_reference * exp(log_X)
    valid = all(ieee_is_finite(X)) .and. all(X > 0.0_rk)

  end subroutine calibration_parameters_from_log


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Evaluate residuals and the scaled least-squares merit function.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine evaluate_calibration_state(mat, X, FVEC, residual, scaled_residual, merit, STRESS_MIN, valid)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: X(2)
    real(rk), intent(out) :: FVEC(2)
    real(rk), intent(out) :: residual(2)
    real(rk), intent(out) :: scaled_residual(2)
    real(rk), intent(out) :: merit
    real(rk), intent(in) :: STRESS_MIN
    logical, intent(out) :: valid

    real(rk) :: target(2)

    FVEC = 0.0_rk
    residual = 0.0_rk
    scaled_residual = 0.0_rk
    merit = huge(1.0_rk)

    target = [mat%Eoed, mat%K0nc]
    valid = all(X > 0.0_rk) .and. all(ieee_is_finite(X)) .and. &
            all(target > 0.0_rk) .and. all(ieee_is_finite(target))
    if (.not. valid) return

    call objective_function(mat, X, FVEC, STRESS_MIN)
    valid = all(ieee_is_finite(FVEC))
    if (.not. valid) return

    residual = target - FVEC
    scaled_residual = residual / target
    merit = 0.5_rk * dot_product(scaled_residual, scaled_residual)
    valid = all(ieee_is_finite(residual)) .and. all(ieee_is_finite(scaled_residual)) .and. &
            ieee_is_finite(merit)

  end subroutine evaluate_calibration_state


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Compute the Jacobian of the scaled response with respect to logarithmic parameters.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine calibration_jacobian_log(mat, log_X, X_reference, jacobian, STRESS_MIN, valid)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: log_X(2)
    real(rk), intent(in) :: X_reference(2)
    real(rk), intent(out) :: jacobian(2,2)
    real(rk), intent(in) :: STRESS_MIN
    logical, intent(out) :: valid

    real(rk), parameter :: DIFFERENCE_INTERVAL = 1.0e-2_rk
    real(rk) :: log_X_perturbed(2)
    real(rk) :: X_perturbed(2)
    real(rk) :: FVEC_minus(2), FVEC_plus(2)
    real(rk) :: target(2)
    real(rk) :: dummy_residual(2), dummy_scaled_residual(2), dummy_merit
    integer(ik) :: i_var
    logical :: minus_valid, plus_valid

    jacobian = 0.0_rk
    target = [mat%Eoed, mat%K0nc]
    valid = all(target > 0.0_rk) .and. all(ieee_is_finite(target))
    if (.not. valid) return

    do i_var = 1, 2
      log_X_perturbed = log_X
      log_X_perturbed(i_var) = log_X(i_var) - 0.5_rk * DIFFERENCE_INTERVAL
      call calibration_parameters_from_log(log_X_perturbed, X_reference, X_perturbed, minus_valid)
      if (minus_valid) then
        call evaluate_calibration_state(mat, X_perturbed, FVEC_minus, dummy_residual, &
                                        dummy_scaled_residual, dummy_merit, STRESS_MIN, minus_valid)
      end if

      log_X_perturbed = log_X
      log_X_perturbed(i_var) = log_X(i_var) + 0.5_rk * DIFFERENCE_INTERVAL
      call calibration_parameters_from_log(log_X_perturbed, X_reference, X_perturbed, plus_valid)
      if (plus_valid) then
        call evaluate_calibration_state(mat, X_perturbed, FVEC_plus, dummy_residual, &
                                        dummy_scaled_residual, dummy_merit, STRESS_MIN, plus_valid)
      end if

      if (.not. minus_valid .or. .not. plus_valid) then
        valid = .false.
        return
      end if

      jacobian(:,i_var) = (FVEC_plus / target - FVEC_minus / target) / DIFFERENCE_INTERVAL
    end do

    valid = all(ieee_is_finite(jacobian))

  end subroutine calibration_jacobian_log


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Solve a two-by-two system using Gaussian elimination with partial pivoting.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine solve_calibration_system(A, b, x, solved)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    real(rk), intent(in) :: A(2,2)
    real(rk), intent(in) :: b(2)
    real(rk), intent(out) :: x(2)
    logical, intent(out) :: solved

    real(rk) :: work_A(2,2), work_b(2)
    real(rk) :: row_A(2), row_b
    real(rk) :: factor, matrix_scale, pivot_tolerance

    x = 0.0_rk
    solved = all(ieee_is_finite(A)) .and. all(ieee_is_finite(b))
    if (.not. solved) return

    work_A = A
    work_b = b
    matrix_scale = maxval(abs(work_A))
    if (matrix_scale <= tiny(1.0_rk)) then
      solved = .false.
      return
    end if

    pivot_tolerance = 100.0_rk * epsilon(1.0_rk) * matrix_scale

    if (abs(work_A(2,1)) > abs(work_A(1,1))) then
      row_A = work_A(1,:)
      work_A(1,:) = work_A(2,:)
      work_A(2,:) = row_A
      row_b = work_b(1)
      work_b(1) = work_b(2)
      work_b(2) = row_b
    end if

    if (abs(work_A(1,1)) <= pivot_tolerance) then
      solved = .false.
      return
    end if

    factor = work_A(2,1) / work_A(1,1)
    work_A(2,2) = work_A(2,2) - factor * work_A(1,2)
    work_b(2) = work_b(2) - factor * work_b(1)

    if (abs(work_A(2,2)) <= pivot_tolerance) then
      solved = .false.
      return
    end if

    x(2) = work_b(2) / work_A(2,2)
    x(1) = (work_b(1) - work_A(1,2) * x(2)) / work_A(1,1)
    solved = all(ieee_is_finite(x))

  end subroutine solve_calibration_system


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Limit the infinity norm of a logarithmic search direction.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine limit_calibration_direction(direction, maximum_norm, valid)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    real(rk), intent(inout) :: direction(2)
    real(rk), intent(in) :: maximum_norm
    logical, intent(out) :: valid

    real(rk) :: direction_norm

    valid = all(ieee_is_finite(direction)) .and. ieee_is_finite(maximum_norm) .and. &
            maximum_norm > 0.0_rk
    if (.not. valid) return

    direction_norm = maxval(abs(direction))
    valid = direction_norm > sqrt(tiny(1.0_rk))
    if (.not. valid) return

    if (direction_norm > maximum_norm) then
      direction = direction * (maximum_norm / direction_norm)
    end if

  end subroutine limit_calibration_direction


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Armijo backtracking line search for one calibration direction.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine calibration_line_search(mat, log_X, X_reference, direction, directional_derivative, &
                                     merit, STRESS_MIN, log_X_trial, X_trial, FVEC_trial, &
                                     residual_trial, scaled_residual_trial, merit_trial, step_length, &
                                     backtracks, accepted)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: log_X(2)
    real(rk), intent(in) :: X_reference(2)
    real(rk), intent(in) :: direction(2)
    real(rk), intent(in) :: directional_derivative
    real(rk), intent(in) :: merit
    real(rk), intent(in) :: STRESS_MIN
    real(rk), intent(out) :: log_X_trial(2)
    real(rk), intent(out) :: X_trial(2)
    real(rk), intent(out) :: FVEC_trial(2)
    real(rk), intent(out) :: residual_trial(2)
    real(rk), intent(out) :: scaled_residual_trial(2)
    real(rk), intent(out) :: merit_trial
    real(rk), intent(out) :: step_length
    integer, intent(out) :: backtracks
    logical, intent(out) :: accepted

    real(rk), parameter :: ARMIJO_COEFFICIENT = 1.0e-4_rk
    real(rk), parameter :: BACKTRACK_FACTOR = 0.5_rk
    real(rk), parameter :: MIN_STEP_LENGTH = 2.0_rk**(-40)
    integer, parameter :: MAX_BACKTRACKS = 40

    logical :: valid

    log_X_trial = log_X
    X_trial = 0.0_rk
    FVEC_trial = 0.0_rk
    residual_trial = 0.0_rk
    scaled_residual_trial = 0.0_rk
    merit_trial = huge(1.0_rk)
    step_length = 1.0_rk
    backtracks = 0
    accepted = .false.

    if (.not. all(ieee_is_finite(direction)) .or. &
        .not. ieee_is_finite(directional_derivative) .or. directional_derivative >= 0.0_rk) return

    do backtracks = 0, MAX_BACKTRACKS
      log_X_trial = log_X + step_length * direction
      call calibration_parameters_from_log(log_X_trial, X_reference, X_trial, valid)

      if (valid) then
        call evaluate_calibration_state(mat, X_trial, FVEC_trial, residual_trial, &
                                        scaled_residual_trial, merit_trial, STRESS_MIN, valid)
      end if

      if (valid) then
        if (merit_trial <= merit + ARMIJO_COEFFICIENT * step_length * directional_derivative) then
          accepted = .true.
          return
        end if
      end if

      step_length = BACKTRACK_FACTOR * step_length
      if (step_length < MIN_STEP_LENGTH) return
    end do

  end subroutine calibration_line_search


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Write one accepted calibration iterate to the CSV history file.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine write_calibration_history_record(history_unit, iteration, residual, relative_error, error_measure, &
                                              tolerance, X, merit, step_length, backtracks)
    implicit none

    integer, intent(in) :: history_unit
    integer, intent(in) :: iteration
    real(rk), intent(in) :: residual(2)
    real(rk), intent(in) :: relative_error(2)
    real(rk), intent(in) :: error_measure
    real(rk), intent(in) :: tolerance
    real(rk), intent(in) :: X(2)
    real(rk), intent(in) :: merit
    real(rk), intent(in) :: step_length
    integer, intent(in) :: backtracks

    integer :: write_iostat
    character(len=512) :: write_iomsg

    write(history_unit,'(i0,10(",",es26.16e3),",",i0)',iostat=write_iostat, &
          iomsg=write_iomsg) iteration, residual(1), residual(2), relative_error(1), &
          relative_error(2), error_measure, tolerance, X(1), X(2), merit, step_length, &
          backtracks
    if (write_iostat /= 0) then
      write(*,'(a)') 'optimize_hs_bricks_internal_constants: failed to write convergence history'
      write(*,'(a)') '  reason: '//trim(write_iomsg)
      error stop
    end if

    flush(history_unit, iostat=write_iostat, iomsg=write_iomsg)
    if (write_iostat /= 0) then
      write(*,'(a)') 'optimize_hs_bricks_internal_constants: failed to flush convergence history'
      write(*,'(a)') '  reason: '//trim(write_iomsg)
      error stop
    end if

  end subroutine write_calibration_history_record


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.08.2026
  !
  !> Close the optional calibration-history stream.
  !
  !>### History
  !>* 24.08.2026, J. Machacek - Initial version
  !
  subroutine close_calibration_history(write_history, history_unit)
    implicit none

    logical, intent(in) :: write_history
    integer, intent(in) :: history_unit

    integer :: close_iostat
    character(len=512) :: close_iomsg

    if (.not. write_history) return

    close(history_unit, iostat=close_iostat, iomsg=close_iomsg)
    if (close_iostat /= 0) then
      write(*,'(a)') 'optimize_hs_bricks_internal_constants: failed to close convergence history'
      write(*,'(a)') '  reason: '//trim(close_iomsg)
      error stop
    end if

  end subroutine close_calibration_history


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2026
  !
  !> Explain a stagnating calibration of alpha and Hpp by the limits of the virtual oedometer test
  !> (objective_function) at sigma_v = pref, which bound the reachable targets Eoedref and K0nc:
  !>  - Without plastic cap strains (Hpp -> infinity) the model gives its largest Eoed. Plastic cap
  !>    strains can only reduce it.
  !>  - The ratio of lateral to axial plastic cap strain, (2p'/3 - q/(chi*alpha)^2)/(2p'/3 + 2q/(chi*alpha)^2),
  !>    takes its maximum 1 for a purely volumetric cap flow (alpha -> infinity). With Hpp such that
  !>    Eoed = Eoedref, this flow gives the smallest K0. A finite alpha adds lateral plastic extension,
  !>    which a larger lateral stress has to compensate.
  !> Both limits are evaluated with objective_function, i.e. with the base HS response (H_i = 1).
  !> The routine only reports; the caller stops.
  !
  !>### History
  !>* 03.11.2026, J. Machacek - Initial version
  !
  subroutine diagnose_calibration_target(mat, STRESS_MIN, routine_name)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: STRESS_MIN
    character(len=*), intent(in) :: routine_name

    ! alpha and Hpp representing alpha -> infinity and Hpp -> infinity: (q/(chi*alpha))^2 and the
    ! plastic cap compliance (about Eoedref/Hpp) are then below 1e-6 of the remaining terms
    real(rk), parameter :: ALPHA_VOLUMETRIC = 1.0e6_rk
    real(rk), parameter :: HPP_RIGID_RATIO = 1.0e6_rk ! Hpp/Eoedref without plastic cap strains
    real(rk), parameter :: HPP_START_RATIO = 0.25_rk  ! Hpp/Eoedref, first lower bound of the bracket
    real(rk), parameter :: BRACKET_TOL = 1.0e-6_rk    ! relative width of the final Hpp bracket
    integer, parameter :: MAX_DECADES = 6
    integer, parameter :: MAX_BISECTIONS = 100

    real(rk) :: FVEC_rigid(2), FVEC(2)
    real(rk) :: Hpp_lower, Hpp_upper, Hpp_mid
    integer :: i
    logical :: bracketed

    write(*,'(a)') trim(routine_name)//': limits of the virtual oedometer test at sigma_v = pref'

    ! Largest Eoed: no plastic cap strains
    call objective_function(mat, [ALPHA_VOLUMETRIC, HPP_RIGID_RATIO*mat%Eoed], FVEC_rigid, STRESS_MIN)
    if (.not. all(ieee_is_finite(FVEC_rigid))) then
      write(*,'(a)') '  the limits could not be evaluated (non-finite response without plastic cap strains)'
      return
    end if
    write(*,'(a,es12.4)') '  largest Eoed (no plastic cap strains, Hpp -> infinity) = ', FVEC_rigid(1)

    if (mat%Eoed >= FVEC_rigid(1)) then
      write(*,'(a,es12.4,a)') '  REASON: Eoedref = ', mat%Eoed, ' exceeds the largest Eoed of the model.'
      write(*,'(a)') '  Plastic cap strains can only reduce Eoed. Reduce Eoedref or increase Eiref or Eurref.'
      return
    end if

    ! Bracket Hpp with Eoed = Eoedref for alpha -> infinity (Eoed increases with Hpp)
    Hpp_upper = HPP_RIGID_RATIO*mat%Eoed
    Hpp_lower = HPP_START_RATIO*mat%Eoed
    bracketed = .false.
    do i = 1, MAX_DECADES
      call objective_function(mat, [ALPHA_VOLUMETRIC, Hpp_lower], FVEC, STRESS_MIN)
      if (.not. all(ieee_is_finite(FVEC))) then
        write(*,'(a)') '  the smallest K0 could not be evaluated (non-finite response)'
        return
      end if
      if (FVEC(1) < mat%Eoed) then
        bracketed = .true.
        exit
      end if
      Hpp_upper = Hpp_lower
      Hpp_lower = 0.1_rk*Hpp_lower
    end do
    if (.not. bracketed) then
      write(*,'(a,es12.4,a)') '  the smallest K0 could not be evaluated (Eoed >= Eoedref down to Hpp = ', Hpp_lower, ')'
      return
    end if

    ! Bisection in log(Hpp)
    do i = 1, MAX_BISECTIONS
      if (Hpp_upper - Hpp_lower <= BRACKET_TOL*Hpp_lower) exit
      Hpp_mid = sqrt(Hpp_lower*Hpp_upper)
      call objective_function(mat, [ALPHA_VOLUMETRIC, Hpp_mid], FVEC, STRESS_MIN)
      if (.not. all(ieee_is_finite(FVEC))) then
        write(*,'(a)') '  the smallest K0 could not be evaluated (non-finite response)'
        return
      end if
      if (FVEC(1) < mat%Eoed) then
        Hpp_lower = Hpp_mid
      else
        Hpp_upper = Hpp_mid
      end if
    end do

    Hpp_mid = sqrt(Hpp_lower*Hpp_upper)
    call objective_function(mat, [ALPHA_VOLUMETRIC, Hpp_mid], FVEC, STRESS_MIN)
    if (.not. all(ieee_is_finite(FVEC))) then
      write(*,'(a)') '  the smallest K0 could not be evaluated (non-finite response)'
      return
    end if
    write(*,'(a,f8.4)') '  smallest K0 for Eoed = Eoedref (volumetric cap flow, alpha -> infinity) = ', FVEC(2)
    write(*,'(a,es12.4,a,es12.4)') '    obtained with Hpp = ', Hpp_mid, ', Eoed = ', FVEC(1)

    if (mat%K0nc < FVEC(2)) then
      write(*,'(a,f8.4,a)') '  REASON: K0nc = ', mat%K0nc, ' is below the smallest K0 of the model for Eoed = Eoedref.'
      write(*,'(a)') '  A finite alpha only increases K0. Increase K0nc, reduce Eoedref or increase Eiref.'
    else
      write(*,'(a)') '  Eoedref and K0nc lie within these limits; the iteration failed numerically.'
    end if

  end subroutine diagnose_calibration_target
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2025
  !
  !> Evaluate the objective function for alpha and Hpp optimization process   
  !> Original verison (VALUAR_F) by Leonardo José Cocco
  !
  !>### History
  !>* 22.12.2025, J. Machacek - Initial version (refactoring, modernizing)
  !>* 28.12.2025, J. Machacek - Remove common block, simplify code
  !>* 01.06.2026, J. Machacek - Use helpers and precomputed mat constants; remove dead tangent D and unused i, j, ctrl
  !>* 01.07.2026, J. Machacek - HS-Brick extension: H_i = 1, i.e. the base HS oedometer response
  !>* 03.11.2026, J. Machacek - Eoed and K0 interpolated linearly to sigma_v = pref; NaN for non-finite stresses
  !>* 10.11.2026, J. Machacek - Moduli of fs from the current stress (interface of return_mapping_mixed_surface)
  !>* 18.11.2026, J. Machacek - Cap centred at the origin: hardening modulus hc with the mean stress
  !
  subroutine objective_function(mat0,X,FVEC,STRESS_MIN)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use compatibility_numgeo_, only: cartesian_to_principal_stress_analytical, pi, roscoe_pq_voigt, invariants_J2_J3
    implicit none

    type(material_properties_ty_), intent(in) :: mat0
    real(rk), intent(in) :: X(2)
    real(rk), intent(in) :: STRESS_MIN
    real(rk), intent(out) :: FVEC(2)
    
    ! Small-strain hardening factor H_i (Eq. 22/23 in [5]): the optimisation is performed with the
    ! base HS model response, i.e. H_i = 1 (Gm = 1, fully degraded small-strain stiffness)
    real(rk), parameter :: H_i = 1.0_rk
    
    
    ! Stress and strain variables
    real(rk) :: stress(4), stress0(4), stress_trial(4), Depsilon(4)
    real(rk) :: S(3), sigma3
    real(rk) :: p_trial, q_trial, p, q, J2, J3
    
    type(material_properties_ty_) :: mat       ! material properties
    
    ! Constitutive matrix
    real(rk) :: dds_dde(4,4)
    
    ! Lode angle and Matsuoka-Nakai parameters
    real(rk) :: chi, Mcs
    
    ! Mobilized friction and dilatancy angles
    real(rk) :: sin_phi_mob, sin_psi_mob, sin_phi_mob_trial, sin_psi_mob_trial
    
    ! Stiffness parametersalpha
    real(rk) :: Eur, stress_minE, hc
    real(rk) :: fac
    
    ! Yield function and hardening variables
    real(rk) :: fs_trial, fc_trial, fs, fc
    real(rk) :: gammapss0, gammapss, pp0, pp
    
    ! Secants (Eoed, K0) of an increment at its mean vertical stress, interpolation weight
    real(rk) :: sigma_v_mid, sigma_v_mid_prev, F_incr(2), F_incr_prev(2), w
    logical :: have_prev
    
    
    ! Initialize hardening variables
    gammapss0 = 0.0_rk
    pp0 = 0.0_rk
    
    ! Extract optimization variables
    mat = mat0
    mat%alpha = X(1)
    mat%Hpp = X(2)
    
    ! Initialize stress state
    stress0 = 0.0_rk
    
    ! Strain increment (oedometer loading)
    Depsilon(:) = 0.0_rk
    Depsilon(2) = -5.0e-6_rk
    
    ! Compute principal stresses
    S = cartesian_to_principal_stress_analytical(4,stress0)
    sigma3 = maxval(S)
    
    ! Stress-dependent stiffness
    stress_minE = max(-sigma3,STRESS_MIN)
    fac = stiffness_factor(stress_minE, mat)
    Eur = mat%Eur * fac
    
    ! Build elastic constitutive matrix
    dds_dde = get_elastic_jacobian(Eur,mat%nu,4)
    
    ! Trial stress
    stress = stress0 + matmul(dds_dde,Depsilon)
    
    ! Compute principal stresses
    S = cartesian_to_principal_stress_analytical(4,stress)
    sigma3 = maxval(S)
    
    ! Determination of invariants and stresses to evaluate the creep function
    call roscoe_pq_voigt(4,stress,p_trial,q_trial)
    call invariants_J2_J3(stress,4,J2,J3)
    
    ! Lode angle dependent formulation for Matsuoka-Nakai criterion
    call lode_shape_factor(J2, J3, mat%sin_phi, chi)
    Mcs = chi * mat%Mc
    
    stress_minE = max(-sigma3,STRESS_MIN)
    hc = 2.0_rk*mat%Hpp * stiffness_factor(stress_minE, mat) * p_trial
    
    ! Critical state friction angle
    
    ! Mobilized friction angle and dilatancy angle
    sin_phi_mob_trial = mob_sin_phi(p_trial, q_trial, chi, mat%apex)
    sin_psi_mob_trial = get_mob_dilatancy_angle(sin_phi_mob_trial, mat%sin_phi_cs, mat%apex, Mcs, p_trial, q_trial)
    
    ! Shear yield function
    fs_trial = cone_yield_function(stress, 4, mat, q_trial, sin_phi_mob_trial, gammapss0, STRESS_MIN)
    
    ! Cap yield function
    fc_trial = yield_function_fc(p_trial, q_trial, pp0, chi, mat%alpha)
    
    ! Main loading loop (oedometer simulation)
    ! The secants of an increment belong to its mean vertical stress. Eoed and K0 at sigma_v = pref are
    ! interpolated linearly between the two increments around pref. The secants of the last increment alone
    ! would jump with the number of increments needed to reach pref and make FVEC discontinuous in X.
    have_prev = .false.
    do
      
      stress_trial = stress
      
      call return_mapping_mixed_surface(stress_trial,4,fs_trial,mat,sin_phi_mob,sin_psi_mob,dds_dde,gammapss0,gammapss,&
                                        stress,p,q,chi,mat%sin_phi_cs,Mcs,fs,fc_trial,fc,pp0,pp,p_trial,q_trial,hc, &
                                          sin_phi_mob_trial,&
                                        sin_psi_mob_trial,H_i,stress_min=STRESS_MIN)
      
      ! Oedometer modulus, K0 and mean vertical stress of the increment
      sigma_v_mid = -0.5_rk*(stress(2) + stress0(2))
      F_incr(1) = (stress(2) - stress0(2)) / Depsilon(2)
      F_incr(2) = (stress(1) - stress0(1)) / (stress(2) - stress0(2))
      
      ! Non-finite stress: the caller rejects X
      if (.not. (ieee_is_finite(sigma_v_mid) .and. all(ieee_is_finite(F_incr)))) then
        FVEC = ieee_value(1.0_rk, ieee_quiet_nan)
        return
      end if
      
      if (sigma_v_mid >= mat%pref) then
        if (have_prev) then
          w = (mat%pref - sigma_v_mid_prev) / (sigma_v_mid - sigma_v_mid_prev)
          FVEC = F_incr_prev + w*(F_incr - F_incr_prev)
        else
          ! The first increment already passes pref
          FVEC = F_incr
        end if
        exit
      end if
      
      sigma_v_mid_prev = sigma_v_mid
      F_incr_prev = F_incr
      have_prev = .true.
      
      gammapss0 = gammapss
      pp0 = pp
      
      stress0 = stress
      
      ! Compute principal stresses
      S = cartesian_to_principal_stress_analytical(4,stress0)
      sigma3 = maxval(S)
      
      ! Update stress-dependent stiffness
      stress_minE = max(-sigma3,STRESS_MIN)
      fac = stiffness_factor(stress_minE, mat)
      Eur = mat%Eur * fac
      
      ! Rebuild elastic constitutive matrix
      dds_dde = get_elastic_jacobian(Eur,mat%nu,4)
      
      ! Apply strain increment
      stress = stress0 + matmul(dds_dde,Depsilon)
      
      ! Compute principal stresses
      S = cartesian_to_principal_stress_analytical(4,stress)
      sigma3 = maxval(S)
      
      ! Determination of invariants and stresses to evaluate the creep function
      call roscoe_pq_voigt(4,stress,p_trial,q_trial)
      call invariants_J2_J3(stress,4,J2,J3)
      
      ! Lode angle dependent formulation for Matsuoka-Nakai criterion
      call lode_shape_factor(J2, J3, mat%sin_phi, chi)
      
      Mcs = chi * mat%Mc
      hc = 2.0_rk*mat%Hpp * stiffness_factor(stress_minE, mat) * p_trial
      
      ! Mobilized friction angle and dilatancy angle
      sin_phi_mob_trial = mob_sin_phi(p_trial, q_trial, chi, mat%apex)
      sin_psi_mob_trial = get_mob_dilatancy_angle(sin_phi_mob_trial, mat%sin_phi_cs, mat%apex, Mcs, p_trial, q_trial)
      
      ! Shear yield function
      fs_trial = cone_yield_function(stress, 4, mat, q_trial, sin_phi_mob_trial, gammapss0, STRESS_MIN)
      
      ! Cap yield function
      fc_trial = yield_function_fc(p_trial, q_trial, pp0, chi, mat%alpha)
      
    end do
    
  end subroutine objective_function
  
  
end module material_hardening_soil_MN_bricks_