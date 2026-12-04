# Geometry optimisation history

Plots the energy (relative to the lowest energy reached) and the norm of
the nuclear gradient per optimisation step on a log scale, for one or
several
[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
results.

## Usage

``` r
plot_geomopt_history(
  x,
  reference = c("common", "each"),
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- x:

  A
  [`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
  result, or a named list of them (e.g. one per optimiser) drawn in
  different colours.

- reference:

  Energy zero of the top panel: `"common"` (default), the lowest energy
  over all runs, to compare optimisers on the same energy surface; or
  `"each"`, each run's own lowest energy, to compare runs of different
  methods, whose total energies differ.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md),
[`plot_scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scf_history.md).

## Examples

``` r
run <- list(energy = c(-76.0, -76.05, -76.0577, -76.05777),
            gradient = c(0.2, 0.05, 0.004, 0.0002))
if (requireNamespace("ggplot2", quietly = TRUE)) plot_geomopt_history(run)
```
