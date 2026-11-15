# Theory

This page intentionally does **not** repeat the model's mathematical formulation — the full
theory is documented on the numgeo documentation site and is kept there as the single source of
truth, so that this repository's documentation and the numgeo documentation never drift apart.

!!! abstract "Hardening Soil (MN, Bricks) — theory manual"
    The complete derivation is given here:

    [:octicons-book-16: Hardening Soil (MN, Bricks) — numgeo theory manual](https://j-machacek.github.io/numgeo/dev/theory/constitutive-models/mechanical-models/hardening-soil-MN-bricks.html){ .md-button .md-button--primary target="_blank" }

    It covers, in order:

    - Stress measures, the shifted (cohesive) mean stress and the Matsuoka–Nakai shape factor
    - Stress-dependent elasticity
    - The shear (cone) and cap yield surfaces
    - Flow rules and the tensile-apex cut-off
    - **The BRICK small-strain stiffness extension**: the man/bricks/string-length mechanical
      analogy, the shear-strain invariant, the sub-incremented elastic predictor, and the
      hardening-enhancement factor $H_i$
    - Degeneration to the base Hardening Soil (MN) model
    - The internal calibration procedure for $\alpha$ and $H_{pp}$
    - The full `props`/`statev` array layout

---

## Stress integration of this version

The constitutive module of this repository is the one of numgeo of 15 November 2026. Compared with the
previous version of this repository (release `2026-08`), the stress update differs in the following points.
The links on this page lead to the development version of the numgeo documentation, which describes this
formulation; the numgeo releases up to `2026-09` describe the previous one. The points are derived in the
integration notes of the theory manual linked above and of the
[base model](https://j-machacek.github.io/numgeo/dev/theory/constitutive-models/mechanical-models/hardening-soil-MN.html#integration-algorithm-notes){ target="_blank" }.

- **Mobilised dilatancy angle.** Below the critical-state friction angle $\varphi_{cs}$ the larger value of
  Rowe's relation and of the contractive relation is used, so that $\psi_{\text{mob}}$ is continuous at
  $\varphi_{cs}$. Nothing changes for $\psi = 0$.
- **Failure surface as second surface.** The Matsuoka&ndash;Nakai failure surface is a second surface of the
  shear mechanism (two-surface return). States at failure lie exactly on it, and the hardening variable
  $\gamma^p$ of the cone follows the stress there.
- **Moduli of the shear yield function.** $E_i$ and $E_{ur}$ in $f_s$ are evaluated at the current stress
  instead of the stress at the start of the (sub-)increment; the derivatives contain the corresponding terms.
- **Sub-stepping.** A strain increment larger than $\|\Delta\varepsilon\|_2 = 4\times10^{-5}$ is integrated
  with sub-increments of this size, the part of an increment beyond the failure surface with sub-increments
  of $5\times10^{-6}$. The partition depends continuously on the strain increment. A sub-increment of
  $4\times10^{-5}$ is always a single step of the brick predictor (its shear strain invariant stays below
  $\gamma_{\text{sub}}^{\max} = 5\times10^{-5}$).
- **First increment.** In the first increment of the first step the hardening variables are initialised from
  the stress at the start of the increment, independently of the strain increment.
- **Local iterations.** The return mappings converge on the yield functions and on the stress residual. At
  the corner of the failure surface and the cap, the cap counts as violated only beyond the tolerance of
  its return mapping, so that a state returned onto this corner is not rejected.
- **Tangent operator.** By default the routine returns the elastic operator of the stress update. Optionally
  it returns the consistent tangent: finite differences of the complete stress update, central differences
  where the two largest principal stresses are equal (see
  [Model parameters](parameters.md#optional-property-tangent-operator)).
- **Cutback request.** If no admissible stress state is found for a strain increment, the routine leaves
  stress and state variables unchanged and requests a smaller increment (see the
  [UMAT interface](components/umat.md#tangent-operator-and-cutbacks)).

With these changes the stress is a continuous function of the strain increment, except at the tensile apex
and where a brick becomes active within a sub-increment (jumps of up to 3 kPa in stress-point tests of
numgeo with single strain increments of up to $4\times10^{-3}$). Results change for existing inputs: see
[Changes](changes.md).

---

## What's specific to this repository

The theory manual describes the *model*, independent of how it is called. What this repository
adds is purely plumbing: three different ways of calling the same, unmodified constitutive
routine.

<div class="hsb-grid" markdown>

<div class="hsb-card" markdown>
### Model parameters
The `props`/`statev` array layout, described from the point of view of this repository's Fortran
API (rather than numgeo's `*.inp` syntax). <br>
[:octicons-arrow-right-16: Model parameters](parameters.md)
</div>

<div class="hsb-card" markdown>
### Base model
The BRICK extension builds on the base Hardening Soil (MN) model — see its theory page for
everything not specific to small-strain stiffness. <br>
[:octicons-arrow-right-16: Hardening Soil (MN) — theory manual](https://j-machacek.github.io/numgeo/dev/theory/constitutive-models/mechanical-models/hardening-soil-MN.html){ target="_blank" }
</div>

</div>

!!! note "Attribution"
    The BRICK extension implemented here is based on Cudny &amp; Truty (2020) and the
    multi-surface concept of Simpson (1992). See [References](references.md) for full citations.
