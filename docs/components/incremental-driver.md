# Incremental driver

<span class="hsb-badge">Element tests</span>

A single-element test driver is the fastest way to check a parameter set, reproduce a laboratory
test, or explore the model's response before committing to a full boundary-value analysis. This
repository ships a ready-to-use build of the **incrementalDriver** by **A. Niemunis** — a
widely-used, UMAT-based driver for exactly this purpose — wired up to call the
Hardening-Soil-MN-Bricks model.

!!! info "Credit"
    The incremental driver itself (`incrementalDriver.f`) was implemented and is kindly provided
    by **Andrzej Niemunis**, and can be downloaded directly from
    [soilmodels.com/idriver](https://soilmodels.com/idriver/). It is fully model-agnostic and unmodified
    here, with one exception: the output format is one character wider (`g18.11` instead of `g17.11`,
    same column width), because the original format prints asterisks for values which round up to the
    next power of ten, e.g. a lateral stress of $-99.999999999996$. Only the UMAT wrapper
    (`material_models.f90`) that dispatches to the Hardening-Soil-MN-Bricks constitutive routine is
    specific to this repository.

    The incrementalDriver has considerably more features than shown on this page (many more step
    and loading-path types, additional output options, ...). For anything beyond the basics
    covered here, consult A. Niemunis' own manual, linked from the page above.

## What it does

The driver reads three plain-text input files, sets up a single integration point at the
prescribed initial stress, and steps it through a prescribed strain- or stress-controlled loading
path, calling the UMAT interface at every increment. Results (strains, stresses and state
variables at every increment) are written to a single output file.

---

## Source & build

| | |
|---|---|
| Source folder | `src/incremental-driver/` (`incrementalDriver.f`, `material_models.f90`) + `src/numgeo-hs-bricks/` (shared: `numgeo_hardening_soil_MN_bricks_.f90`, `compatibility_numgeo_.f90`, `precision_.f90`) |
| Visual Studio project | `VisualStudio/IncrementalDriver/` — open `IncrementalDriver.sln` and build; no manual compiler setup needed |
| Executable | `IncrementalDriver.exe` |

See [Building the code](../building.md) for compiling it yourself, or use the ready-built
executable in `examples/IncrementalDriver/` directly (see below).

!!! tip "Prebuilt executable"
    `examples/IncrementalDriver/IncrementalDriver.exe` is already built and sitting next to a
    working set of input files — just double-click it to run the shipped example, no build step
    required. See [Examples](../examples.md#incremental-driver-example).

---

## Input files

An incrementalDriver simulation always needs three files: a **parameter file** with the
constitutive model's parameters, an **initial state file**, and a **test file** specifying the
boundary conditions of the lab test to be simulated. This driver expects them with fixed names in
its working directory:

`parameters.inp`
:   The material name, `nprops`, and the 16 parameter values — see
    [Model parameters](../parameters.md). Example (glacial till, Cudny &amp; Truty 2020, Eq. 44):

    ```
        Hardening-Soil-MN-Bricks     cmname
        16           nprops
        8.5d3        E50
        6.15d3       Eoed
        25.75d3      Eur
        0.7          m
        6            c
        28           phi
        6            psi
        0.29         nu
        100          pref
        0.8          K0nc
        0.9          Rf
        15.46d3      Eiref
        0.517        alpha
        9.608d3      Hpp
        3d-4         gamma_07
        60d3         G0
    ```

`initialconditions.inp`
:   `ntens`, the initial stress state, and `nstatv` (must be `73`):

    ```
     6        ntens
     -100     stress(1)
     -100     stress(2)
     -100     stress(3)
      0       stress(4)
      0       stress(5)
      0       stress(ntens)
      73      nstatv    number of state variables
    ```

`test.inp`
:   The output filename and the loading path, using the driver's own step syntax. Example — a
    drained triaxial compression test (`*TriaxialE1`), 5000 increments, target axial strain
    $-25\,\%$, radial stress held constant:

    ```
    output_CD.out
    *TriaxialE1
    5000 100 1
    -0.25
    *END
    ```

!!! note "Both `alpha`/`Hpp` and gamma07/G0 must be supplied"
    Unlike some numgeo workflows, the incremental driver does **not** run the internal
    calibration automatically unless `alpha` and `Hpp` are both left at `0` in `parameters.inp` —
    in that case `material_models.f90` calls `optimize_hs_bricks_internal_constants` once, at the
    first increment, and prints the calibrated values to the console (see
    [Model parameters](../parameters.md#the-internal-constants-alpha-and-hpp)). With `Eiref = 0` it calls
    `optimize_hs_bricks_initial_stiffness` instead, which determines `Ei`, together with `alpha` and `Hpp`
    if both are zero (see [Model parameters](../parameters.md#initial-stiffness-from-e50)).

---

## Optional: consistent tangent

The driver performs a fixed number of equilibrium iterations per increment (the second number of the step
line in `test.inp`, `100` in the example) with the tangent operator returned by the model. With the default
elastic operator, stress-controlled components converge slowly once the material yields. The driver then
prints `I cannot apply the prescribed stress components` and continues with the remaining error: in the
shipped example the radial stress deviates by up to $0.23\,\text{kPa}$ from the prescribed
$-100\,\text{kPa}$.

With the optional 17th property `tangent = 2` (see
[Model parameters](../parameters.md#optional-property-tangent-operator)) the model returns the consistent
tangent and the iteration converges: no such message, radial stress within $10^{-8}\,\text{kPa}$. Set
`nprops` to `17` and append one line to `parameters.inp`:

```
    17           nprops
    ...
    60d3         G0
    2            tangent
```

The run then takes longer, because the driver always performs all iterations and every one of them
evaluates the tangent (shipped example: about 150 s instead of 13 s).

If the model finds no admissible stress state for a strain increment, the wrapper stops with an error
message: the driver cannot repeat an increment with a smaller size. Reduce the size of the increments in
`test.inp` in that case.

---

## Running it

Run `IncrementalDriver.exe` from a directory containing the three input files above (see
[Examples](../examples.md) for the exact, ready-to-run example shipped in this repository). The
driver writes its results to the output file named on the first line of `test.inp` (`output_CD.out`
in the example above): one row per increment, with strain, stress and all state-variable values.

For BRICK-specific behaviour, the two columns of interest are `statev(6)` (`Gm`, the running
small-strain stiffness ratio) and `statev(7)` (`n_bricks`, the number of currently active bricks)
— see [Model parameters](../parameters.md#state-variables-statev).

`parameters.inp`
:   The material name, `nprops`, and the 16 parameter values — see
    [Model parameters](../parameters.md). Example (glacial till, Cudny &amp; Truty 2020, Eq. 44):

    ```
        Hardening-Soil-MN-Bricks     cmname
        16           nprops
        8.5d3        E50
        6.15d3       Eoed
        25.75d3      Eur
        0.7          m
        6            c
        28           phi
        6            psi
        0.29         nu
        100          pref
        0.8          K0nc
        0.9          Rf
        15.46d3      Eiref
        0.517        alpha
        9.608d3      Hpp
        3d-4         gamma_07
        60d3         G0
    ```

`initialconditions.inp`
:   `ntens`, the initial stress state, and `nstatv` (must be `73`):

    ```
     6        ntens
     -100     stress(1)
     -100     stress(2)
     -100     stress(3)
      0       stress(4)
      0       stress(5)
      0       stress(ntens)
      73      nstatv    number of state variables
    ```

`test.inp`
:   The output filename and the loading path, using the driver's own step syntax. Example — a
    drained triaxial compression test (`*TriaxialE1`), 5000 increments, target axial strain
    $-25\,\%$, radial stress held constant:

    ```
    output_CD.out
    *TriaxialE1
    5000 100 1
    -0.25
    *END
    ```

!!! note "Both `alpha`/`Hpp` and gamma07/G0 must be supplied"
    Unlike some numgeo workflows, the incremental driver does **not** run the internal
    calibration automatically unless `alpha` and `Hpp` are both left at `0` in `parameters.inp` —
    in that case `material_models.f90` calls `optimize_hs_bricks_internal_constants` once, at the
    first increment, and prints the calibrated values to the console (see
    [Model parameters](../parameters.md#the-internal-constants-alpha-and-hpp)). With `Eiref = 0` it calls
    `optimize_hs_bricks_initial_stiffness` instead, which determines `Ei`, together with `alpha` and `Hpp`
    if both are zero (see [Model parameters](../parameters.md#initial-stiffness-from-e50)).

---

## Running it

Run `IncrementalDriver.exe` from a directory containing the three input files above (see
[Examples](../examples.md) for the exact, ready-to-run example shipped in this repository). The
driver writes its results to the output file named on the first line of `test.inp` (`output_CD.out`
in the example above): one row per increment, with strain, stress and all state-variable values.

For BRICK-specific behaviour, the two columns of interest are `statev(6)` (`Gm`, the running
small-strain stiffness ratio) and `statev(7)` (`n_bricks`, the number of currently active bricks)
— see [Model parameters](../parameters.md#state-variables-statev).
