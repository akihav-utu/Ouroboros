# Normal mode animations

`normal_mode_frames()` makes frames `x + sin(2 pi k / nframes) * d`
along a displacement `d`, scaled so that the largest atomic displacement
is `amplitude` Angstrom. `addNormalMode()` animates one mode of a
[`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
result with
[`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md),
or one elastic network mode of a protein
([`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)):
then the whole structure moves as a cartoon (every atom with the Calpha
of its residue), the default `amplitude` is 3 Angstrom, and `...` may
hold `representation`, `color`, `param`, `ligands` and the player
settings of
[`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md).

## Usage

``` r
normal_mode_frames(x, displacement, amplitude = 0.25, nframes = 20)

addNormalMode(
  NGLVieweR,
  mf,
  modes = NULL,
  mode = 1,
  amplitude = 0.25,
  nframes = 20,
  ...
)
```

## Arguments

- x:

  A molecule (the equilibrium geometry).

- displacement:

  Matrix `[atom, xyz]` of the mode.

- amplitude:

  Largest atomic displacement in Angstrom.

- nframes:

  Frames per period.

- NGLVieweR:

  An NGLVieweR widget.

- mf:

  A PySCF mean-field object (for the geometry, and for the harmonic
  analysis if `modes` is not given), or an
  [`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)
  result.

- modes:

  A
  [`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
  or
  [`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)
  result.

- mode:

  Number of the mode (1 = lowest frequency).

- ...:

  Further arguments of
  [`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md).

## Value

`normal_mode_frames()`: a list of `ouroboros_molecule`.
`addNormalMode()`: the widget, with the frequency (cm^-1) in
`attr(widget, "frequency")` (molecules) or the eigenvalue in
`attr(widget, "eigenvalue")` (elastic network modes).

## Examples

``` r
water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                  c(0.1173, -0.4692, -0.4692))
d <- rbind(c(0, 0, -0.07), c(0, 0.42, 0.56), c(0, -0.42, 0.56))
frames <- normal_mode_frames(water, d, amplitude = 0.2, nframes = 10)
length(frames)
#> [1] 10
```
