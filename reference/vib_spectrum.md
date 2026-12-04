# Broadened infrared and Raman spectra

`vib_spectrum()` broadens the sticks of
[`vibrational_intensities()`](https://akihav-utu.github.io/Ouroboros/reference/vibrational_intensities.md)
with Lorentzians (or Gaussians) whose height is the stick intensity, as
[`td_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md)
does for electronic spectra. `plot_vib_spectrum()` draws a spectrum with
its sticks; a named list of spectra is drawn in one plot in different
colours, and spectra of both types (IR and Raman) in two panels.

## Usage

``` r
vib_spectrum(
  x,
  type = c("IR", "Raman"),
  fwhm = 10,
  shape = c("lorentzian", "gaussian"),
  scale = 1,
  range = NULL,
  npoints = 2000
)

plot_vib_spectrum(
  spectrum,
  colors = NULL,
  reference = NULL,
  reverse = FALSE,
  breaks = 500,
  minor_breaks = 100,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- x:

  A
  [`vibrational_intensities()`](https://akihav-utu.github.io/Ouroboros/reference/vibrational_intensities.md)
  result, or a data frame with `wavenumber` and `ir_intensity` and/or
  `raman_activity` (and optionally `mode` and `symmetry`, used in the
  hover texts).

- type:

  `"IR"` or `"Raman"`.

- fwhm:

  Full width at half maximum of the line shapes, in cm^-1.

- shape:

  `"lorentzian"` or `"gaussian"`.

- scale:

  Scale factor of the wavenumbers.

- range:

  Wavenumber range; by default 0 to the highest mode + 5 fwhm.

- npoints:

  Number of points of the broadened spectrum.

- spectrum:

  A `vib_spectrum`, or a named list of them.

- colors:

  Named colours for a list of spectra (default: a palette).

- reference:

  Reference wavenumbers drawn as dashed vertical lines: a numeric vector
  or a data frame with `value` and `label`.

- reverse:

  Draw the wavenumber axis from high to low, as infrared spectra usually
  are.

- breaks, minor_breaks:

  Spacing of the labelled (long) and of the unlabelled (short) ticks of
  the wavenumber axis, in cm^-1.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

`vib_spectrum()`: a list of class `vib_spectrum` with `sticks` (`mode`,
`wavenumber`, `intensity`, `symmetry`), `spectrum` (`wavenumber`,
`intensity`), `type`, `unit`, `fwhm`, `scale`. `plot_vib_spectrum()`: a
ggplot object (or a plotly object with `interactive = TRUE`).

## Details

Harmonic frequencies are above the observed fundamentals (HF by about 10
%); `scale` multiplies the wavenumbers, e.g. 0.9 for HF/6-31G\*.

## Examples

``` r
x <- data.frame(mode = 1:3, wavenumber = c(1650, 3800, 3900),
                ir_intensity = c(100, 10, 60), raman_activity = c(5, 120, 40))
ir <- vib_spectrum(x, "IR")
ir
#> <vib_spectrum> IR, 3 modes, lorentzian FWHM 10 cm-1
#>  mode wavenumber intensity symmetry
#>     1       1650       100         
#>     2       3800        10         
#>     3       3900        60         
if (requireNamespace("ggplot2", quietly = TRUE)) {
  # print(p) draws it; the Raman unit has a superscript 4, which the
  # plain pdf() device cannot draw (see the Plots note in ?Ouroboros)
  p <- plot_vib_spectrum(list(IR = ir, Raman = vib_spectrum(x, "Raman")))
}
```
