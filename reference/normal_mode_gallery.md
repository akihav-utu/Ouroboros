# Gallery of normal modes

All (or some) normal modes of a molecule as a grid of pictures with one
interactive viewer: clicking a picture shows that mode animated, with
arrows for the displacements. Each mode is an animation from
[`normal_mode_frames()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md).
Built on the same gallery as
[`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md),
so the page needs only one WebGL viewer however many modes it shows.

## Usage

``` r
normal_mode_gallery(
  x,
  modes = NULL,
  which = NULL,
  titles = NULL,
  captions = NULL,
  arrows = TRUE,
  arrow_color = "#CC3311",
  amplitude = 0.3,
  nframes = 20,
  timeout = 40,
  ncol = 6,
  view = getOption("Ouroboros.view", "three-quarter"),
  tilt = "auto",
  width = "640px",
  height = "440px",
  hint = paste("Click a picture to animate that mode.", if (arrows)
    "Arrows: the displacement;", "key r resets the view.")
)
```

## Arguments

- x:

  The molecule: a PySCF mean-field object or Mole, or anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts, in the geometry of the harmonic analysis.

- modes:

  A
  [`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
  result (computed from `x` if `NULL` and `x` is a PySCF object).

- which:

  Indices of the modes to show (default all).

- titles:

  Titles of the pictures (HTML), one per mode in `which`; default "k.
  wavenumber cm^-1".

- captions:

  Captions (HTML) below the titles, e.g. the symmetry species and
  intensities; default none.

- arrows:

  Draw the displacement arrows.

- arrow_color:

  Colour of the arrows.

- amplitude:

  Largest atomic displacement of the animation, in Angstrom.

- nframes, timeout:

  Frames per vibrational period and milliseconds per frame.

- ncol:

  Number of pictures per row.

- view:

  Starting orientation of every picture, as in
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md);
  each picture gets the view of the molecule, so the orientation is the
  same for all modes.

- tilt:

  Tilt of the three-quarter view in degrees, or `"auto"` (default): 40
  degrees for a planar molecule, so that displacements out of the plane
  are seen at 64 % of their length and those in the plane at 77 %;
  otherwise the rule of
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md).

- width, height:

  Size of the viewer.

- hint:

  Text above the pictures (HTML), or `NULL`.

## Value

A browsable 'htmltools' tag list (viewer and picture grid), for example
for
[`save_html_page()`](https://akihav-utu.github.io/Ouroboros/reference/save_html_page.md).

## See also

[`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md),
[`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md),
[`vibrational_intensities()`](https://akihav-utu.github.io/Ouroboros/reference/vibrational_intensities.md).

## Examples

``` r
water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                  c(0.1173, -0.4692, -0.4692))
# three hand-made modes in place of a harmonic analysis
nm <- array(0, c(3, 3, 3))
nm[1, , ] <- rbind(c(0, 0, -0.07), c(0, 0.42, 0.56), c(0, -0.42, 0.56))
nm[2, , ] <- rbind(c(0, 0, 0.05), c(0, 0.58, -0.40), c(0, -0.58, -0.40))
nm[3, , ] <- rbind(c(0, 0.07, 0), c(0, -0.56, 0.43), c(0, -0.56, -0.43))
modes <- list(freq_wavenumber = c(1600, 3650, 3750), norm_mode = nm)
g <- normal_mode_gallery(water, modes, ncol = 3)
```
