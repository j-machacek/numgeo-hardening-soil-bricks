# Model parameters

This page documents the `props`/`statev` array layout as used by the Fortran API in this
repository. For the meaning of the underlying physical quantities, see the
[theory manual](https://j-machacek.github.io/numgeo/dev/theory/constitutive-models/mechanical-models/hardening-soil-MN-bricks.html){ target="_blank" }.

All three components described under [Components](components/index.md) — the incremental driver,
the calibration tool and the UMAT interface — use exactly this layout.

---

## Model identifier

The model is selected by name:

```
Hardening-Soil-MN-Bricks
```

!!! note "Exact matching, not a substring search"
    `Hardening-Soil-MN` (the base model's identifier) is itself a prefix of
    `Hardening-Soil-MN-Bricks`. The dispatch code in `material_models.f90` and `umat.f90`
    therefore compares the **first whitespace-delimited token** of the material name exactly,
    rather than searching for it as a substring — a substring search would risk one model
    silently swallowing requests meant for the other.

---

## Material parameters (`props`)

The model requires **`nprops = 16`** parameters, in the following order. A 17th entry is optional and selects
the tangent operator, see [below](#optional-property-tangent-operator).

| # | Symbol | Unit | Description |
|---|--------|------|-------------|
| 1 | `E50` | F/A | Secant stiffness at 50 % of the deviatoric strength (at `pref`); target of the determination of `Ei` if `Ei = 0` |
| 2 | `Eoed` | F/A | Oedometric (constrained) tangent stiffness (at `pref`) |
| 3 | `Eur` | F/A | Unloading/reloading stiffness (at `pref`); also sets $G_{ur}^{ref} = E_{ur}/2(1+\nu)$ |
| 4 | `m` | – | Exponent of the power-law stress dependency of stiffness |
| 5 | `c` | F/A | Cohesion |
| 6 | `phi` | deg | Friction angle (converted to radians internally) |
| 7 | `psi` | deg | Dilatancy angle (converted to radians internally) |
| 8 | `nu` | – | Unloading/reloading Poisson's ratio (assumed constant across the small-strain range) |
| 9 | `pref` | F/A | Reference stress for the stiffness laws |
| 10 | `K0nc` | – | Coefficient of lateral earth pressure for normal consolidation |
| 11 | `Rf` | – | Failure ratio $q_f / q_a$ |
| 12 | `Ei` | F/A | Initial loading stiffness (at `pref`). `0`: determined from `E50`, see [below](#initial-stiffness-from-e50) |
| 13 | `alpha` | – | Cap shape constant — **internal**, see [below](#the-internal-constants-alpha-and-hpp) |
| 14 | `Hpp` | F/A | Cap hardening modulus — **internal**, see [below](#the-internal-constants-alpha-and-hpp) |
| 15 | `gamma07` | – | Shear strain at which the small-strain secant shear modulus has decayed to 70 % of `G0`. HS-Small defines its parameter of the same name at 72.2 % of `G0`: enter 1.113 times the HS-Small value |
| 16 | `G0` | F/A | Small-strain reference shear modulus (at `pref`), valid immediately after a strain reversal |

!!! warning "Parameter validity"
    `G0` must not be smaller than $G_{ur}^{ref}=E_{ur}/2(1+\nu)$. If `G0 > Gur_ref`, `gamma07`
    must be strictly positive. Setting `G0 = Gur_ref` degenerates the model exactly to the base
    Hardening Soil (MN) model — a convenient way to disable the small-strain extension without
    switching models. Both conditions are checked and enforced with a diagnostic `error stop` if
    violated.

---

## Optional property: tangent operator

| # | Symbol | Unit | Description |
|---|--------|------|-------------|
| 17 | `tangent` | – | Tangent operator returned by the model: `1` = elastic operator of the stress update (default, also for `nprops = 16`); `2` = consistent tangent |

With `tangent = 2` the model returns the derivative of the complete stress update with respect to the strain
increment, by finite differences of the stress update (forward differences; central differences where the
two largest principal stresses are equal). Increments which are elastic and not sub-stepped (strain
increments up to $4\times10^{-5}$) keep the elastic operator, which is their derivative.

- The consistent tangent is **unsymmetric** (non-associated flow). In Abaqus the material needs
  `*User Material, constants=17, unsymm`. CalculiX uses its symmetric part only, see
  [UMAT (CalculiX) interface](components/calculix.md#tangent-operator-and-convergence).
- A plastic integration point costs 6 additional stress updates per call (4 for `ntens = 4`), twice as many
  with central differences.
- On the failure surface the consistent tangent is in general not elliptic for $\psi < \varphi$; in a
  boundary-value problem with a failure zone the equilibrium iteration can then diverge where the elastic
  operator still converges linearly. Compare both settings for a new type of analysis.
- Any other value of `props(17)` stops the analysis with an error message.

The [incremental driver](components/incremental-driver.md#optional-consistent-tangent) and the
[UMAT interface](components/umat.md#tangent-operator-and-cutbacks) read this entry; the
[calibration tool](components/calibration.md) accepts and ignores it.

---

## State variables (`statev`)

The model requires **`nstatev = 73`** state variables (the UMAT accepts more, the additional ones are not used):

| # | Symbol | Description |
|---|--------|-------------|
| 1 | `void_ratio` | Reserved (void ratio; only the dilatancy cut-off of numgeo uses it, which the interfaces of this repository do not expose) |
| 2 | `gammapss` | Accumulated plastic shear strain measure $\gamma^p$ |
| 3 | `pp` | Preconsolidation stress / cap size $p_p$ |
| 4 | `p` | Current mean stress $p$ (output) |
| 5 | `q` | Current deviatoric stress $q$ (output) |
| 6 | `Gm` | Small-strain stiffness ratio $G_m$ (running minimum of $G_{ref,t}/G_{ur}^{ref}$, always $\ge 1$) |
| 7 | `n_bricks` | Number of currently active ("dragged") bricks, `0`–`10` — diagnostic only |
| 8–13 | `sn` | "Man" strain, tensorial shear components (order 11, 22, 33, 12, 13, 23) |
| 14–73 | `snb` | Brick anchor-point strains — 6 tensorial shear components per brick, 10 bricks |

All 73 state variables can be initialised to zero. On the very first increment of an analysis
(`kstep = 1`, `kinc = 1`) the model initialises `gammapss`/`pp` from the stress at the start of that
increment (as in the base model; `pp` only if `statev(3)` is not positive), and the BRICK state
(variables 6–73) to the virgin small-strain condition: `Gm = G0/Gur_ref`, no strings taut yet. The
initial values do not depend on the strain increment, so they are the same in every equilibrium
iteration of that increment.

---

## Sign convention

Stress and strain follow the standard Abaqus/numgeo convention: **compression is negative**.
Voigt components are ordered `[11, 22, 33, 12, 13, 23]`.

---

## The internal constants `alpha` and `Hpp`

`props(13)` (`alpha`) and `props(14)` (`Hpp`) are **not independent physical inputs** — they are
internal cap constants, calibrated so that the model reproduces the prescribed `Eoed` and `K0nc`
under oedometric loading. They are obtained once, from the twelve primary parameters, with

```fortran
call optimize_hs_bricks_internal_constants(props, nprops)   ! fills props(13)=alpha, props(14)=Hpp
```

a routine provided directly by `numgeo_hardening_soil_MN_bricks_.f90`. It performs the identical
virtual-oedometer calibration as the base model, evaluated at the fully degraded (base-model)
stiffness — `gamma07`/`G0` (parameters 15/16) do not influence the result.

!!! info "Where this matters"
    This is exactly what the [calibration tool](components/calibration.md) automates, and it is
    why it exists as a separate, standalone program: computing `alpha`/`Hpp` runs a small Newton
    iteration that is only meant to be executed **once per parameter set** — not automatically on
    every element/integration point, which is why the [UMAT interface](components/umat.md)
    deliberately does *not* calibrate automatically (see that page for details).

### Initial stiffness from E50

`props(12)` (`Ei`) can be given as `0`. It is then determined such that a simulated drained triaxial
compression test at $\sigma_3 = p_{ref}$, from the isotropic, normally consolidated state, reproduces the
secant stiffness `E50`:

```fortran
call optimize_hs_bricks_initial_stiffness(props, nprops, calibrate_cap)   ! fills props(12)=Ei
```

With `calibrate_cap = .true.` the routine determines `alpha` and `Hpp` for every trial value of `Ei`, so
that `E50`, `Eoed` and `K0nc` are reproduced together; otherwise it keeps the given `alpha` and `Hpp`. Like
the oedometer test, the triaxial test is simulated at the fully degraded stiffness: `gamma07`/`G0` do not
influence the result.

A positive `Ei` is used as given. `E50` then enters the model only through the exponent of the hardening
enhancement of the small-strain extension.

Not every parameter set has such an `Ei`. For the glacial till of the
[incremental-driver example](examples.md#incremental-driver-example) (`K0nc = 0.8`) no value of `Ei`
reproduces `E50`: the simulated `E50` reaches about a third of the given one at most ($2.9$ instead of
$8.5\,\text{MPa}$). The search towards larger values ends as soon as the simulated `E50` no longer
increases with `Ei` while it is still smaller than the given `E50`; the routine then stops with a
message, and `Ei` has to be given.

| Component | `Ei = 0` | `alpha = Hpp = 0` |
|---|---|---|
| [Incremental driver](components/incremental-driver.md) | determined at the first call, together with `alpha` and `Hpp` if both are zero | determined at the first call |
| [Calibration tool](components/calibration.md) | determined, together with `alpha` and `Hpp` if both are zero | determined |
| [UMAT interface](components/umat.md) | stops with a message | stops with a message |
