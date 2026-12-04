# Electronic absorption spectrum from TDDFT/TDA

`td_spectrum()` takes the excitation energies (`td$e`) and oscillator
strengths (`td$oscillator_strength()`) of a converged PySCF `tdscf` or
`tddft` object and broadens them with Gaussians. `plot_spectrum()` draws
the spectrum with the sticks; given a named list of spectra (for example
one per method) it draws them in one plot in different colours.

## Usage

``` r
td_spectrum(
  td,
  fwhm = 0.3,
  unit = c("eV", "nm", "Eh"),
  npoints = 1000,
  range = NULL
)

plot_spectrum(
  spectrum,
  colors = NULL,
  reference = NULL,
  states = NULL,
  bands = NULL,
  wavelength_axis = FALSE,
  unit = NULL,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- td:

  A converged PySCF TDA/TDHF/TDDFT object, or a data frame with `energy`
  (Hartree), `f` (oscillator strength) and optionally `label` (e.g. the
  symmetry and character of each state, shown in the hover text).

- fwhm:

  Full width at half maximum of the Gaussians, in eV.

- unit:

  Unit of the x axis: `"eV"`, `"Eh"` or `"nm"`; default the unit given
  to `td_spectrum()`.

- npoints:

  Number of points of the broadened spectrum.

- range:

  Energy range in eV; by default the transitions +- 3 fwhm.

- spectrum:

  A `td_spectrum`, or a named list of them.

- colors:

  Named colours for a list of spectra (default: a palette).

- reference:

  Reference transition energies drawn as vertical lines: a numeric
  vector (in the unit of the plot), or a data frame with `value`,
  `label` and optionally `linetype` (default `"dashed"`). Labels are
  written along the lines at the top of the plot.

- states:

  Optional states without intensities (e.g. EOM-CCSD), drawn as short
  ticks below the axis: a data frame with `value` (in the unit of the
  plot) and optionally `label` and `series` (the legend entry, default
  `"states"`).

- bands:

  Optional shaded ranges, e.g. observed absorption bands: a data frame
  with `from`, `to` (in the unit of the plot) and optionally `label`
  (written at the top) and `fill`.

- wavelength_axis:

  With an energy axis, also show the wavelength (nm) on a top axis.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

`td_spectrum()`: a list of class `td_spectrum` with `sticks` (`state`,
`energy` in Hartree, `energy_ev`, `wavelength_nm`, `f`) and `spectrum`
(`energy_ev`, `wavelength_nm`, `intensity`, the sum of Gaussians with
height `f`). `plot_spectrum()`: a ggplot object (or a plotly object with
`interactive = TRUE`).
