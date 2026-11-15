# UMAT (Abaqus) vs. numgeo

The two previous validations check the constitutive routine itself against external references.
This one checks something different: that the **Abaqus UMAT interface reproduces the results of
the parent code, numgeo**, from which it was extracted — i.e. that `user.for`/`umat.f90`/`sdvini.f90`
correctly translate Abaqus' calling convention into the same constitutive routine numgeo calls
directly, without introducing any transcription error along the way.

## Test

The [shipped UMAT example](../examples.md#umat-example) (`examples/umat/element test/triax-hs-bricks.inp`) —
a single axisymmetric element, drained triaxial compression to $-10\,\%$ axial strain, dense Hostun
sand parameters with the BRICK extension active — run two ways: once through Abaqus/UMAT, once
through native numgeo, with identical material parameters and loading path.

<figure class="hsb-fig-wrap" markdown>
![Abaqus UMAT vs. native numgeo](../assets/figures/hs-mn-bricks-umat-vs-numgeo.png){ .hsb-fig }
<figcaption>
Drained triaxial compression to -10% axial strain: Abaqus (via the UMAT interface) against
native numgeo, for identical parameters and loading.
</figcaption>
</figure>

Over the full loading range, the deviatoric stress $q$ agrees to a mean absolute difference of
$0.9$&nbsp;kPa and a maximum of $8.6$&nbsp;kPa (about $2\,\%$ of the peak $q$), concentrated in the
first $0.2\,\%$ of axial strain where $q$ is changing most rapidly and the two runs' increment
sizes differ; the volumetric strain $\varepsilon_v$ agrees to within $0.05$ percentage points
throughout. At the end of loading the two paths agree almost exactly: $\Delta q = 0.02$&nbsp;kPa
and $\Delta\varepsilon_v = 0.04$ percentage points.

!!! warning "Computed with the previous version"
    The Abaqus and numgeo curves of the figure and the numbers above were computed with the previous
    version of the constitutive module (release `2026-08`). The UMAT of the present version has not been run in
    Abaqus yet.

## Present version: incremental driver vs. numgeo

For the present version the same check was made between the incremental driver, which calls the same
UMAT-convention wrapper and the same constitutive module, and native numgeo (single element, binary
output with full precision):

| Test (parameters of the element test above) | Largest stress difference |
|---|---|
| Drained triaxial compression to $-10\,\%$ in 400 increments, consistent tangent in both codes | $3\times10^{-7}$&nbsp;kPa (relative $6\times10^{-10}$) |
| Eight strain-controlled paths (oedometric, undrained triaxial, simple shear, extension to failure, mixed; 8 to 250 increments; Hostun sand and glacial till) | $5\times10^{-9}$ to $3.5\times10^{-6}$&nbsp;kPa (relative $10^{-11}$ to $2\times10^{-9}$) |

These differences are at the level of the tolerance of the local iterations of the model; the two
executables are built with different floating-point options. With the default elastic operator and 100
iterations per increment, the driver itself does not fully converge on the drained test (radial stress
off by $0.12$&nbsp;kPa, axial stress by $0.6$&nbsp;kPa at the end); see
[Incremental driver](../components/incremental-driver.md#optional-consistent-tangent).

!!! info "What this does and doesn't validate"
    This comparison isolates the **UMAT translation layer** — it says nothing new about the
    constitutive model itself (that's what the [Benz](hs-mn-benz.md) and
    [ZSoil](hs-mn-bricks-zsoil.md) comparisons are for), but it is the direct evidence that using
    the model through Abaqus gives the same physics as using it through numgeo or the
    [incremental driver](../components/incremental-driver.md), not an independently-behaving
    reimplementation.

## Boundary-value verification

The same interface has additionally been exercised in a spatially non-uniform finite-element
problem. The [axisymmetric circular shallow-foundation benchmark](circular-shallow-foundation.md)
compares the complete pressure-settlement response obtained with native numgeo and Abaqus/UMAT
for the same geometry, material parameters and loading history.

