# Changes

## Development version (after release 2026-08)

This entry applies to the development version `dev` of the code and of this documentation, i.e. to the
branch `main` after the release `2026-08`. The release `2026-08` (see the version selector) contains and
documents the previous version.

The constitutive module `numgeo_hardening_soil_MN_bricks_.f90` is now the module of numgeo of
18 November 2026 (numgeo-src commit `56e7bcf` with the end of the search for `Ei` of the same day). The release `2026-08` was synchronised with numgeo in August 2026.

!!! warning "Results change for existing inputs"
    The same input gives different results than with the release `2026-08` (see the
    [table below](#how-much-the-results-change)): slightly without cohesion, by a few percent with a
    cohesion of a few kPa, and much more with a large cohesion, because the cap is now centred at the
    origin. The internal constants `alpha` and `Hpp` of a parameter set also change and should be
    determined again with the [calibration tool](components/calibration.md).

### What changed in the model

- The mobilised dilatancy angle is continuous at the critical-state friction angle.
- The Matsuoka&ndash;Nakai failure surface is a second surface of the shear mechanism; states at failure
  lie exactly on it.
- The moduli of the shear yield function follow the current stress.
- The deviatoric stress $q$ and its second derivatives in the local iterations of the cone are computed
  from the deviatoric stress components, accurate also for a nearly isotropic stress (computed from the
  absolute components, $q^2$ lost its digits by cancellation for $q \ll \lVert\boldsymbol{\sigma}\rVert$, e.g.
  near the apex with a cohesion). The 11 Hardening Soil benchmarks of numgeo gave the same results with
  and without this change.
- Strain increments larger than $4\times10^{-5}$ are integrated with sub-increments, the part beyond the
  failure surface with sub-increments of $5\times10^{-6}$; results depend less on the increment size.
- The state of the first increment is initialised from the stress at its start.
- The local iterations converge on the yield functions and on the stress residual; failed return mappings
  are detected, sub-increments are refined, and a cutback is requested if no admissible state is found.
- At the corner of the failure surface and the cap, the cap counts as violated only beyond the tolerance of
  its return mapping; a stress state on this corner is accepted.
- `Ei = 0` is allowed: the initial stiffness is then determined such that a simulated drained triaxial test
  reproduces `E50` (see [Model parameters](parameters.md#initial-stiffness-from-e50)). If no `Ei` does, the
  search ends with a message as soon as the simulated `E50` no longer increases with `Ei`.
- The cap is an ellipse centred at the origin of the $p$&ndash;$q$ plane,
  $f_c = q^2/(\chi\alpha)^2 + \langle p\rangle^2 - p_p^2$ with $\langle p\rangle = \max(p, 0)$, as in Benz
  (2007), PLAXIS and Cudny &amp; Truty (2020). In the release `2026-08` it was shifted by $c\cot\varphi$
  like the cone. With the shifted cap the `alpha` which reproduces `K0nc` decreased strongly with the
  cohesion (1.8 for $c = 0$, 0.4 for $c = 500$&nbsp;kPa, 0.2 for $c = 2000$&nbsp;kPa in a sand-like parameter
  set), such a flat cap yielded during the whole shearing, and drained triaxial tests stayed far below
  their strength. Now `alpha` is 1.3 to 2.3 for these cohesions. Results without cohesion are not
  affected.

See [Theory](theory.md#stress-integration-of-this-version) for the details and the links to the numgeo
theory manual.

### What changed in the interfaces

| Component | Change |
|---|---|
| UMAT (Abaqus) | 16 material constants work as before. Optional 17th constant: tangent operator (`2` = consistent tangent, needs `unsymm`). A cutback request of the model sets `PNEWDT = 0.25`. Stops with a message if `Ei = 0` is given, as for `alpha = Hpp = 0`. More than 73 state variables are accepted. Errors end the job with a nonzero exit status. |
| UMAT (CalculiX) | New: `ccx_umat.f90` assembles the UMAT for CalculiX, see [UMAT (CalculiX) interface](components/calculix.md). |
| Incremental driver | Optional 17th property as for the UMAT. The wrapper stops with a message if the model requests a cutback. Output format one character wider (`g18.11`, same columns): the old format printed asterisks for values such as $-99.999999999996$. `Ei = 0`: `Ei` is determined at the first call, together with `alpha` and `Hpp` if both are zero. |
| Calibration tool | Accepts a parameter file with 16 or 17 properties. Determines the constants given as zero, as numgeo does: `Ei` if it is zero, `alpha` and `Hpp` if both are zero. Given `alpha` and `Hpp` are kept; the release `2026-08` overwrote them. |
| Compatibility layer | New routine `cartesian_to_principal_stress` (principal stresses by Jacobi iteration). |

### How much the results change

Release `2026-08` against the development version, both built with the same compiler (Intel `ifx`
2023.2.0) and run with the same input:

| Case | Change |
|---|---|
| [Incremental-driver example](examples.md#incremental-driver-example) (glacial till, drained triaxial compression, 5000 increments) | With the constants of the release (`alpha` 0.515, `Hpp` 9866): $q$ at most $-4.1\,\text{kPa}$ ($-3\,\%$, at $\varepsilon_1 = 6.5\,\%$); $-3.9\,\%$ at $1\,\%$, $-0.01\,\%$ at $25\,\%$. $\varepsilon_v$: at most $0.25$ percentage points. The example now ships with the constants determined for this version (next row). |
| [Benz, drained](validation/hs-mn-benz.md) (dense Hostun sand, 2000 increments) | Stress ratio: at most $-1.1\,\%$. $\varepsilon_v$: at most $0.011$ percentage points. |
| [Benz, undrained](validation/hs-mn-benz.md) | $q$: $-0.8$ to $+0.5\,\%$ for $\varepsilon_{ax} > 0.2\,\%$, up to $-3.4\,\%$ below. |
| Calibration, glacial till ($c = 6$&nbsp;kPa) | `alpha` $0.514542 \rightarrow 0.516670$, `Hpp` $9867.2 \rightarrow 9608.1$ |
| Calibration, dense Hostun sand ([example](examples.md#calibration-example) input) | `alpha` $1.447582 \rightarrow 1.447362$, `Hpp` $75207.8 \rightarrow 75067.3$ |
| [Overshooting check](validation/hs-mn-bricks-overshoot.md), monotonic path, constants of the release | Axial strain identical to four digits up to $\sigma_a = 175\,\text{kPa}$. The cap yields from $180\,\text{kPa}$ (before $182\,\text{kPa}$); at $187\,\text{kPa}$ the axial strain is $1.09\,\%$ instead of $0.97\,\%$. |

The shipped executables of the release `2026-08` were built with `ifx` 2025.3.2; the compiler alone changes
the driver example by $6\times10^{-4}\,\text{kPa}$ at most.

### What was checked

- The constitutive module is the numgeo module except for its `use` statements and four lines of its
  header history. In a stress-point driver built with the same compiler options both give identical results
  (all 16 printed digits) on 76 stress and strain paths: four soils, stress vectors with four and six
  components, with and without small-strain stiffness, `Ei` given and determined, both tangent operators.
- The incremental driver of this version agrees with the numgeo module in a stress-point driver to a relative
  stress difference of $3\times10^{-9}$ or better on four strain-controlled element tests and of $10^{-7}$ on
  two drained triaxial tests (dense Hostun sand and glacial till). The comparison with native numgeo on nine
  element tests (see
  [UMAT (Abaqus) vs. numgeo](validation/umat-vs-numgeo.md#present-version-incremental-driver-vs-numgeo))
  was made before the cap was centred at the origin.
- With the cap centred at the origin, the cap yields where $q^2/\alpha^2 + p^2 = p_p^2$ for every cohesion
  (stress-point test of numgeo: $345.09$&nbsp;kPa as the closed form, for $c = 0$ to $2000$&nbsp;kPa), and
  isotropic compression agrees with its closed form within $0.3\,\%$.
- The UMAT in CalculiX 2.24 agrees with native numgeo on 40 element tests and on the circular shallow
  foundation, see [UMAT (CalculiX) vs. numgeo](validation/calculix-vs-numgeo.md).
- The UMAT bundle (`user.for`) compiles as one free-form file with the compiler options of an Abaqus
  environment file.
- **Not checked:** the UMAT has not been run in Abaqus with this version. The Abaqus results of the
  [element test](validation/umat-vs-numgeo.md) and of the
  [circular shallow foundation](validation/circular-shallow-foundation.md), and the curve of the
  [ZSoil comparison](validation/hs-mn-bricks-zsoil.md), stem from the release `2026-08`.
