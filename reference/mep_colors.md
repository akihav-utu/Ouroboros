# Vivid colour scales for a potential on a density surface

Chooses the colour domain and the colour scales of an electrostatic
potential surface
([`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md),
MEP gallery items) from the values on the surface itself, so that the
colours are not mostly the centre colour (white for `"rwb"`, green for
`"gaussview"`). Two rules, both measured over the surface area (grid
points near `isolevel`, weighted by \\\|\nabla\rho\|\\, i.e.
\\\delta(\rho - \rho_0)\|\nabla\rho\|\\):

## Usage

``` r
mep_colors(
  density,
  potential,
  isolevel = 0.001,
  scales = c("rwb", "gaussview"),
  probs = 0.95,
  contrast = TRUE,
  n = 33L
)
```

## Arguments

- density, potential:

  Cubes of the electron density and of the potential on the same grid
  ([`density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md),
  [`mep_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md)).

- isolevel:

  Density of the surface (e/bohr^3).

- scales:

  Names of
  [`color_scales()`](https://akihav-utu.github.io/Ouroboros/reference/color_scale.md).

- probs:

  Area quantile of \\\|V\|\\ used as the domain.

- contrast:

  Resample the scales with the exponent \\\gamma\\ (rule 2).

- n:

  Number of colours of each resampled scale.

## Value

A list: `domain` (potential units of the cube, \\\pm m\\), `gamma`,
`median` (area-median \\\|V\|\\) and `scales` (named list of colour
vectors, lowest value first) for `colorScale` and
[`addColorScaleToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addColorScaleToggle.md).

## Details

1.  Domain: symmetric about 0 (red = negative), \\\pm\\ the `probs`
    quantile of \\\|V\|\\ over the area, so that a few extreme spots
    (lone pairs, acidic hydrogens) do not set the scale for the whole
    surface.

2.  Contrast: the colours are resampled at \\t' =
    \mathrm{sign}(t)\|t\|^\gamma\\, \\t = V/\mathrm{domain}\\, with
    \\\gamma\\ chosen so that the area-median \\\|V\|\\ lands halfway
    out on the scale (\\\gamma = \log 0.5 /
    \log(\mathrm{median}/\mathrm{domain})\\, limited to 0.3-1; 1 when
    the median is already halfway or more). The sign of the potential
    and the centre at 0 are kept.

For the surface itself an opaque or nearly opaque surface (opacity 0.9
or more; a transparent surface over a white background is paler) and a
matte material (`material = "matte"`, no white highlight) keep the
colours saturated.

## Examples

``` r
if (FALSE) { # \dontrun{
rho <- density_cube(mf); pot <- mep_cube(mf)
mc <- mep_colors(rho, pot, isolevel = 0.001)
NGLVieweR_mole(mf) |>
  addMep(mf, colorScale = mc$scales$rwb, domain = mc$domain, material = "matte") |>
  addColorScaleToggle(mc$scales)
} # }
```
