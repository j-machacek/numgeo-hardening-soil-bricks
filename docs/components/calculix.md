# UMAT (CalculiX) interface

<span class="hsb-badge">CalculiX</span>

The UMAT of this repository also runs in the free finite-element code
[CalculiX](http://www.calculix.de/){ target="_blank" }. CalculiX calls the same `umat.f90` and the same
constitutive module as Abaqus; only the file which assembles them is different: `ccx_umat.f90` instead of
`user.for`. The results agree with native numgeo, see
[CalculiX vs. numgeo](../validation/calculix-vs-numgeo.md).

## Source & build

| | |
|---|---|
| Source folder | `src/hs-bricks-umat/` (`ccx_umat.f90`, `umat.f90`) + `src/numgeo-hs-bricks/` (shared: `numgeo_hardening_soil_MN_bricks_.f90`, `compatibility_numgeo_.f90`, `precision_.f90`) |
| File to compile | `ccx_umat.f90` |
| Tested with | CalculiX 2.24, gfortran 16.2 (Windows) |

CalculiX does not compile user subroutines as part of a job. The UMAT is linked into the solver once, in place of
the empty `umat.f` of the CalculiX sources. In the source folder of CalculiX (`CalculiX/ccx_2.24/src`):

```bash
repo=/path/to/numgeo-hardening-soil-bricks
gfortran -O2 -frecursive -fopenmp -c "$repo/src/hs-bricks-umat/ccx_umat.f90" -o umat.o
make
```

`ccx_umat.f90` includes the other files relative to its own location, so nothing has to be copied. `make` keeps
the new `umat.o` as long as it is newer than `umat.f`; check this if your build starts from a clean folder.

- `-frecursive` and `-fopenmp` place the local arrays on the stack: CalculiX calls the UMAT from several threads.
- The interface uses 4-byte integers, the default of CalculiX. A CalculiX built with `-fdefault-integer-8` has not
  been tested.

---

## Material definition

```text
*Material, name=ABAQUSHARDENING-SOIL-MN-BRICKS
*Depvar
73
*User Material, constants=16
30e3, 30e3, 90e3, 0.55, 0, 42, 16, 0.25
100, 0.4, 0.9, 65.5e3, 1.46, 72028, 2e-4, 108e3
0
```

- **Name.** The prefix `ABAQUS` selects the small-strain Abaqus interface of CalculiX, which removes the prefix
  and calls the UMAT with `HARDENING-SOIL-MN-BRICKS`.
- **Constants.** The 16 constants of [Model parameters](../parameters.md), optionally with the
  [tangent operator](#tangent-operator-and-convergence) as 17th. CalculiX reads one more number, the
  **temperature** (`0` above). It does not count in `constants=`.
- **State variables.** At least 73. CalculiX allocates the largest `*Depvar` of all materials for every
  integration point, so with other user materials in the model the number may be larger.
- **Calibration.** `alpha`, `Hpp` and `Ei` are not calibrated by the UMAT, as in
  [Abaqus](umat.md#using-it-in-abaqus). Determine them with the [calibration tool](calibration.md).

---

## Initial state

**Stresses** are given for every integration point, in the order $\sigma_{xx}$, $\sigma_{yy}$, $\sigma_{zz}$,
$\sigma_{xy}$, $\sigma_{xz}$, $\sigma_{yz}$, compression negative:

```text
*Initial Conditions, type=STRESS
1, 1, -100, -100, -100, 0, 0, 0
1, 2, -100, -100, -100, 0, 0, 0
...
```

CalculiX expands plane and axisymmetric elements to solids, and the stresses are needed at the points of the
expanded element: 27 for `CAX8` (three layers of the nine points of the element, one after the other).
`footing.py` in `benchmarks/calculix-vs-numgeo/` writes them for a $K_0$ state.

**State variables** need no input for a normally consolidated soil: the model initialises them in the first
increment. A preconsolidation stress `pp` (state variable 3) can be prescribed in the input file. The first line of a
point holds the element, the point and the first six state variables, the next lines the other 67 with eight values
per line, see `benchmarks/calculix-vs-numgeo/calculix/hostun-cdoc.inp`:

```text
*Initial Conditions, type=SOLUTION
1, 1, 0, 0, 400, 0, 0, 0
0, 0, 0, 0, 0, 0, 0, 0
...
```

!!! danger "Do not use `type=SOLUTION, USER` with the original `sdvini.f`"
    The `sdvini.f` of CalculiX sets **all** state variables to 1. The model would take this as a given
    preconsolidation stress of 1 (kPa) and as an existing strain history. Omit the keyword, give the values
    explicitly, or replace `sdvini.f` by your own version. The `sdvini.f90` of the Abaqus example is not part of
    `ccx_umat.f90`; it prescribes `pp` = 100 kPa for that example.

---

## Analysis settings

- **Use `*Static` steps.** At the start of a `*Dynamic` step CalculiX 2.24 computes the initial accelerations. In
  this call it passes zero stresses to the UMAT and continues with the returned ones, so the initial stress state is
  lost. The UMAT recognises this call and stops with a message.
- **Small strains.** Only the small-strain interface (prefix `ABAQUS`) is supported. `NLGEOM` and the prefix
  `ABAQUSNL` have not been tested.
- **Cutback.** If the model finds no admissible stress state, the UMAT sets `PNEWDT = 0.25` as in Abaqus, and CalculiX
  repeats the increment with a smaller time increment.
- **Errors in the input** (number of constants or state variables, unknown model name, missing `alpha`/`Hpp`) stop
  the job with a message and a nonzero exit status.

### Tangent operator and convergence

CalculiX takes only a **symmetric** operator from a UMAT; `umat_abaqus.f` averages `DDSDDE` with its transpose. The
consistent tangent of this model (17th constant equal to `2`) is unsymmetric and loses its quadratic convergence.

- **Element tests.** Both operators converge, the consistent tangent faster also in its symmetrised form: the
  [drained triaxial compression](../validation/calculix-vs-numgeo.md) of Hostun sand needs 402 iterations for 200
  increments. With the elastic operator CalculiX reduces the increments and needs 5700 iterations.
- **Boundary-value problems.** Use the elastic operator (16 constants) and allow more iterations. In the
  [circular shallow foundation](../validation/calculix-vs-numgeo.md#circular-shallow-foundation) the symmetrised
  consistent tangent led to smaller and smaller increments already below 20 kPa footing pressure. The elastic
  operator converged, but only linearly, and the default iteration limits of CalculiX stopped the progress at
  160 kPa.

The foundation was computed with these controls:

```text
*Step, inc=100000
*Static
0.0125, 1., 1.e-6, 0.0125
*Controls, parameters=TIME INCREMENTATION
1000, 1000, 1000, 1000, 1000, 4, , 10
*Controls, parameters=FIELD
1.e-3, 1.e-2
```

| Parameter | Default | Here | Effect |
|---|---|---|---|
| $I_0$, $I_R$ (first, second) | 4, 8 | 1000 | The convergence rate is not judged early; slow but steady convergence is accepted |
| $I_P$ (third) | 9 | 1000 | CalculiX otherwise accepts residual forces of 2 % from the tenth iteration on |
| $I_C$, $I_L$ (fourth, fifth) | 16, 10 | 1000 | Maximum number of iterations; number above which the next increment is reduced |
| $R_n$ (first of `FIELD`) | 0.005 | 0.001 | Tolerance of the residual forces. With slow linear convergence the default can leave a visible error |

CalculiX extrapolates the last displacement increment, so with small increments many of them need few iterations. As the
failure zone at the footing edge grows, single increments take hundreds. With the elastic operator the number of
iterations also increases with the size of the mesh:

| Foundation, 0 to 400 kPa | Increments | Iterations | Most in one increment | Computing time |
|---|---|---|---|---|
| 256 elements | 80 | 1008 | 288 | 7 min, 26 threads |
| 2500 elements | 82 | 6350 | 944 | 107 min, 28 threads |

With 2500 elements one increment close to 400 kPa did not converge within 1000 iterations and was repeated with half the
size.
