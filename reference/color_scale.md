# Colour scales for potentials and densities

Colours for surfaces and maps coloured by a value, from the lowest to
the highest value, for the `colorScale` of
[`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md)
or the `palette` of
[`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md)
and similar functions. Two conventions:

## Usage

``` r
color_scale(name = "rwb", quantity = c("potential", "density"))

color_scales()
```

## Arguments

- name:

  Scale name, see `color_scales()`.

- quantity:

  `"potential"` (red low) or `"density"` (red high).

## Value

`color_scale()`: a character vector of colours, lowest value first.
`color_scales()`: the scale names.

## Details

- potentials (`quantity = "potential"`): red is negative (electron
  rich), blue positive (electron poor), as in GaussView and most MEP
  figures;

- densities (`quantity = "density"`, also density differences and spin
  densities): red is the higher value.

|  |  |  |
|----|----|----|
| Scale | Potential, low to high | Density, low to high |
| `"rwb"` | red, white (0), blue | blue, white (0), red |
| `"gaussview"` | red, orange, yellow, green (0), turquoise, blue | blue, turquoise, green, yellow, orange, red |

`"rwb"` is NGL's red-white-blue scale, the default of
[`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md)
(e.g. the MEP figure of the DFT example page). `"gaussview"` is the
GaussView (and Spartan) MEP rainbow, a hue sweep from red (0 degrees) to
blue (240 degrees) at full saturation, given as nine colours 30 degrees
apart. With a symmetric domain, `c(-m, m)`, zero is white (`"rwb"`) or
green (`"gaussview"`); for a density, which is not negative, use
`c(0, max)` to span the whole scale. NGL interpolates between the
colours in HCL space,
[`grDevices::colorRamp()`](https://rdrr.io/r/grDevices/colorRamp.html)
in RGB; with these colours the two agree closely.

## Examples

``` r
color_scale()
#> [1] "red"   "white" "blue" 
color_scale("gaussview", "density")
#> [1] "#0000FF" "#0080FF" "#00FFFF" "#00FF80" "#00FF00" "#80FF00" "#FFFF00"
#> [8] "#FF8000" "#FF0000"
if (FALSE) { # \dontrun{
NGLVieweR_mole(mf) |> addMep(mf, colorScale = "gaussview")
} # }
```
