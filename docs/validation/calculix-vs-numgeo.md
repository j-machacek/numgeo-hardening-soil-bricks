# UMAT (CalculiX) vs. numgeo

This page checks that the [UMAT in CalculiX](../components/calculix.md) gives the results of the parent code, numgeo,
for the present version of the model: first in 40 element tests, then in the
[circular shallow foundation](#circular-shallow-foundation). numgeo calls its own, built-in model
(`*Mechanical = Hardening-Soil-MN-Bricks`), not the UMAT. All input files, results and scripts are in
`benchmarks/calculix-vs-numgeo/`.

| | |
|---|---|
| CalculiX | 2.24, built with gfortran 16.2, UMAT through `ccx_umat.f90` |
| numgeo | build of 20 December 2026 with the same constitutive module |
| Computed | 22 December 2026 |

## Element tests

A unit cube of dense Hostun sand or glacial till (parameters [below](#parameters)) follows 12 loading paths. The
triaxial tests start at 100 kPa, the other paths at a vertical stress of 10 and 100 kPa. This gives 40 tests with 200
increments each. Both programs use the same increments and the consistent tangent.

<figure class="hsb-fig-wrap" markdown>
![Triaxial tests in CalculiX and numgeo](../assets/figures/hs-mn-bricks-calculix-triaxial.png){ .hsb-fig }
<figcaption>
Drained triaxial tests at a lateral pressure of 100 kPa. OC: overconsolidated, with a prescribed preconsolidation stress
of 400 kPa. The markers are selected states of the CalculiX analysis.
</figcaption>
</figure>

<figure class="hsb-fig-wrap" markdown>
![Strain paths in CalculiX and numgeo, initial stress 100 kPa](../assets/figures/hs-mn-bricks-calculix-strain-paths-100.png){ .hsb-fig }
<figcaption>
Strain-controlled paths from a vertical stress of 100 kPa. Small-strain stiffness and its recovery after a load
reversal are visible in the unloading loops and in the cyclic test.
</figcaption>
</figure>

??? example "The same paths from a vertical stress of 10 kPa"
    <figure class="hsb-fig-wrap" markdown>
    ![Strain paths in CalculiX and numgeo, initial stress 10 kPa](../assets/figures/hs-mn-bricks-calculix-strain-paths-10.png){ .hsb-fig }
    <figcaption>
    Strain-controlled paths from a vertical stress of 10 kPa.
    </figcaption>
    </figure>

The table gives the largest difference of a stress component between any of the 16 integration points in CalculiX and
numgeo over the whole test, and this difference relative to the largest stress of the test. With two initial stresses
the larger value is given.

| Path | Hostun sand, kPa | relative | Glacial till, kPa | relative |
|---|---|---|---|---|
| Triaxial compression | 0.0005 | $1.1\times10^{-6}$ | 0.0005 | $2.6\times10^{-6}$ |
| Triaxial extension | 0.00005 | $5.0\times10^{-7}$ | 0.00005 | $5.0\times10^{-7}$ |
| Triaxial compression, unloading and reloading | 0.0005 | $1.2\times10^{-6}$ | 0.0005 | $2.9\times10^{-6}$ |
| Triaxial compression, overconsolidated | 0.0005 | $1.1\times10^{-6}$ | 0.0005 | $2.0\times10^{-6}$ |
| Oedometer | 0.0005 | $1.5\times10^{-6}$ | 0.0005 | $2.3\times10^{-6}$ |
| Oedometer, unloading and reloading | 0.0005 | $1.5\times10^{-6}$ | 0.0005 | $2.3\times10^{-6}$ |
| Isotropic compression | 0.005 | $1.8\times10^{-6}$ | 0.005 | $2.7\times10^{-6}$ |
| Plane strain compression | 0.0005 | $2.0\times10^{-6}$ | 0.0005 | $3.5\times10^{-6}$ |
| Constrained unloading | 0.00005 | $5.0\times10^{-7}$ | 0.00005 | $5.0\times10^{-7}$ |
| Simple shear | 0.00005 | $2.6\times10^{-6}$ | 0.00005 | $5.1\times10^{-7}$ |
| Cyclic simple shear | 0.00005 | $2.8\times10^{-6}$ | 0.00005 | $5.1\times10^{-7}$ |
| Compression and shear | 0.0005 | $2.4\times10^{-6}$ | 0.0005 | $3.8\times10^{-6}$ |

These differences are the rounding of the output files, which contain six (numgeo) and seven (CalculiX) digits. The
preconsolidation stress and the accumulated plastic shear strain agree to a relative difference of $5\times10^{-6}$,
the strains, which are partly free in the triaxial tests, to $5\times10^{-8}$.

## Circular shallow foundation

The foundation of the [Abaqus benchmark](circular-shallow-foundation.md) checks the interface with a different stress
history in every integration point and with the equilibrium iterations of the solver. Geometry, material, initial
stresses and gravity are those of the Abaqus input file. The pressure increases to 400 kPa in steps of at
most 5 kPa. Both programs use the elastic operator and the same mesh of eight-node axisymmetric elements:

- **Fine mesh:** 2500 elements of 0.2 m, the mesh of the Abaqus benchmark.
- **Coarse mesh:** 256 elements, 0.2 m at the footing and larger away from it.

<figure class="hsb-fig-wrap" markdown>
![Circular shallow foundation in CalculiX and numgeo with two meshes](../assets/figures/hs-mn-bricks-calculix-footing.png){ .hsb-fig }
<figcaption>
Circular shallow foundation with the fine mesh (top) and the coarse mesh (bottom). Left: settlement of the footing
centre. Right: settlement of the surface at the end of loading, negative values are heave; the markers are the nodes of
the mesh.
</figcaption>
</figure>

| Settlement of the footing centre, mm | 100 kPa | 200 kPa | 300 kPa | 400 kPa |
|---|---|---|---|---|
| Fine mesh, CalculiX with the UMAT | 14.822 | 29.608 | 44.071 | 58.589 |
| Fine mesh, numgeo | 14.800 | 29.582 | 44.037 | 58.590 |
| Coarse mesh, CalculiX with the UMAT | 14.819 | 29.595 | 44.013 | 58.409 |
| Coarse mesh, numgeo | 14.807 | 29.591 | 44.011 | 58.433 |

- **Footing centre.** The largest difference between the programs over the whole loading path is 0.05 mm with the fine
  and 0.08 mm with the coarse mesh. The mesh itself changes the settlement at 400 kPa by 0.2 mm (0.3 %).
- **Surface.** At 400 kPa the settlements agree within 0.1 mm below the footing and outside of it, except next to the
  footing edge: between 0.8 m and 1.8 m from the axis with the fine mesh, between 0.9 m and 1.4 m with the coarse mesh.
- **Footing edge.** At 1.2 m from the axis the heave is 30 mm in CalculiX and 35 mm in numgeo with the fine mesh, and 14 mm
  and 12 mm with the coarse mesh. The cohesionless sand fails there at a free surface without confinement. The heave
  depends on the mesh and on the tolerance of the equilibrium iterations.

The following table shows this dependence for the fine mesh at 380 kPa. CalculiX lies between the results of numgeo with
force tolerances of $10^{-3}$ and $10^{-4}$ next to the footing edge. The comparison above uses $10^{-4}$. With
$3\times10^{-5}$ numgeo stopped at 390 kPa, with $10^{-5}$ at 323 kPa.

| Settlement at 380 kPa, mm | numgeo, $10^{-3}$ | numgeo, $10^{-4}$ | numgeo, $3\times10^{-5}$ | CalculiX |
|---|---|---|---|---|
| Footing centre | 55.41 | 55.56 | 55.48 | 55.61 |
| 0.8 m from the axis | 51.24 | 52.19 | 52.16 | 52.14 |
| 1.0 m, footing edge | 46.92 | 53.05 | 53.31 | 52.32 |
| 1.2 m | 2.23 | −20.06 | −21.37 | −17.19 |
| 1.5 m | 9.66 | 8.17 | 8.01 | 8.42 |
| 3.0 m | 2.33 | 2.32 | 2.30 | 2.33 |

The [element tests](#element-tests) show that both programs get the same stresses from the material routine. The remaining
differences are therefore attributed to the solution of the whole model:

- **Tolerance.** With the elastic operator the iterations converge linearly, and the two programs measure the residual
  forces differently. The tolerances are tighter than the defaults: $10^{-3}$ of the mean nodal force in CalculiX,
  $10^{-4}$ in numgeo, which refers to the forces of the whole model including its weight.
- **Load increments.** CalculiX keeps increments of 5 kPa up to 390 kPa with the fine and to the end with the coarse mesh.
  numgeo reduces them when the iterations converge slowly: above 300 kPa to about 0.2 kPa with the fine and 2 kPa with the
  coarse mesh (median).

The settings for CalculiX are explained in
[Tangent operator and convergence](../components/calculix.md#tangent-operator-and-convergence).

!!! note "Load"
    The loading of the Abaqus benchmark up to 1000 kPa has not been repeated in CalculiX: with the fine mesh the analysis
    to 400 kPa took 107 minutes, and close to 400 kPa a single increment already needs up to 944 iterations.

## Parameters

| | E50 | Eoed | Eur | m | c | φ | ψ | ν | pref | K0nc | Rf | Ei | alpha | Hpp | gamma07 | G0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hostun sand | 30000 | 30000 | 90000 | 0.55 | 0 | 42 | 16 | 0.25 | 100 | 0.4 | 0.9 | 65500 | 1.46 | 72028 | 0.0002 | 108000 |
| Glacial till | 8500 | 6150 | 25750 | 0.7 | 6 | 28 | 6 | 0.29 | 100 | 0.8 | 0.9 | 15460 | 0.517 | 9608 | 0.0003 | 60000 |

Units kPa and degrees, see [Model parameters](../parameters.md). `Ei`, `alpha` and `Hpp` are given explicitly in both
programs, so that neither calibrates them. The foundation uses the material of the Abaqus benchmark, a Hostun sand with
`alpha` = 1.47 and `Hpp` = 41194.

## Repeat the comparison

```bash
cd benchmarks/calculix-vs-numgeo
python evaluate.py                                    # check the archived results
python evaluate.py --ccx <ccx> --numgeo <numgeo>      # run the 40 element tests again
python footing.py                                     # check the archived foundation, both meshes
python footing.py --ccx <ccx> --numgeo <numgeo>       # run the foundation again, coarse mesh
python footing.py --mesh fine --ccx <ccx> --numgeo <numgeo> --threads 28   # fine mesh, takes about two hours
python plot.py                                        # figures of this page
```

`<ccx>` is a CalculiX executable with the UMAT, see
[UMAT (CalculiX) interface](../components/calculix.md#source-build). `cases.py` defines soils and paths.

!!! info "What this does and doesn't validate"
    As for the [Abaqus UMAT](umat-vs-numgeo.md), the comparison verifies the interface: units, signs, component order,
    state variables and tangent operator arrive in the model as in numgeo. It says nothing new about the constitutive
    model itself; see the comparisons with [Benz](hs-mn-benz.md) and [ZSoil](hs-mn-bricks-zsoil.md).
