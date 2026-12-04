# Geometry optimisation with a trajectory

Optimises the geometry with one of PySCF's optimiser interfaces and
records the geometry, energy and gradient of every step through its
`callback`:

## Usage

``` r
geomopt_trajectory(
  mf,
  maxsteps = 100,
  verbose = FALSE,
  solver = c("geomeTRIC", "berny"),
  grid_response = FALSE,
  ...
)
```

## Arguments

- mf:

  A PySCF mean-field (or other gradient-capable) object.

- maxsteps:

  Maximum number of optimisation steps.

- verbose:

  Show the optimiser's log. By default it is captured and returned in
  the `log` element.

- solver:

  `"geomeTRIC"` (default) or `"berny"`.

- grid_response:

  For Kohn-Sham (DFT) results: include the response of the integration
  grid in the nuclear gradient (PySCF's `grid_response`). The grid
  points move with the atoms, and PySCF's default gradient leaves out
  the resulting terms. For most functionals the difference is small, but
  for grid-sensitive meta-GGAs such as SCAN the gradient without it can
  be so inconsistent with the energy that the optimisation does not
  converge.

- ...:

  Further arguments of the solver's
  [`kernel()`](https://rdrr.io/r/stats/kernel.html) (e.g. `constraints`
  for geomeTRIC, or convergence thresholds).

## Value

A list with `frames` (a list of `ouroboros_molecule`, one per step, for
[`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md)
or
[`write_xyz()`](https://akihav-utu.github.io/Ouroboros/reference/read_xyz.md)),
`energy` (Hartree, one per step), `gradient` (norm of the nuclear
gradient, Hartree/Bohr, one per step), `mol` (the optimised PySCF
`Mole`), `solver` and `log` (the optimiser's output when
`verbose = FALSE`) and `converged` (whether the optimiser met its
convergence criteria within `maxsteps`; a warning is given when it did
not).

## Details

- `solver = "geomeTRIC"`: `pyscf.geomopt.geometric_solver`, with
  translation-rotation internal coordinates (Wang and Song, 2016);

- `solver = "berny"`: `pyscf.geomopt.berny_solver`, PyBerny's
  implementation of the Berny algorithm (Schlegel, 1982) in redundant
  internal coordinates.

Needs 'RPySCF' and the optimiser's Python package, which is not
installed with PySCF: `geometric` (geomeTRIC) or `pyberny` (PyBerny,
imported as `berny`).

- with reticulate's managed environment (the default when
  `RETICULATE_PYTHON` is not set): `reticulate::py_require("geometric")`
  or `reticulate::py_require("pyberny")`;

- with your own Python (`RETICULATE_PYTHON`, a conda or virtual
  environment): install it there, e.g. `pip install geometric pyberny`,
  or `reticulate::py_install("pyberny")`, then restart R.

Convergence thresholds are passed through `...` with the optimiser's own
names: for geomeTRIC `convergence_energy`, `convergence_grms`,
`convergence_gmax`, `convergence_drms`, `convergence_dmax`; for PyBerny
`gradientmax`, `gradientrms`, `stepmax`, `steprms`.

## References

L.-P. Wang and C. Song, Geometry optimization made simple with
translation and rotation coordinates, J. Chem. Phys. 144, 214108 (2016).
[doi:10.1063/1.4952956](https://doi.org/10.1063/1.4952956)

H. B. Schlegel, Optimization of equilibrium geometries and transition
structures, J. Comput. Chem. 3, 214-218 (1982).
[doi:10.1002/jcc.540030212](https://doi.org/10.1002/jcc.540030212)

## See also

[`plot_geomopt_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_geomopt_history.md).
