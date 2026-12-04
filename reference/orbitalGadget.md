# Interactive orbital viewer

A Shiny gadget for exploring the orbitals of a mean-field result: choose
the orbital (and spin), the isovalue and the molecule representation.
Orbital grids are computed once and cached. The isovalue slider changes
the surfaces in place
([`NGLVieweR::updateRepresentation()`](https://rdrr.io/pkg/NGLVieweR/man/updateRepresentation.html)),
keeping the view. "Done" returns the current widget. Needs 'shiny' and
'RPySCF'.

## Usage

``` r
orbitalGadget(
  mf,
  n = 4,
  isolevel = 0.05,
  nx = 50,
  viewer = shiny::paneViewer()
)
```

## Arguments

- mf:

  A converged PySCF mean-field object or a
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)
  result.

- n:

  Number of orbitals below the HOMO and above the LUMO to offer.

- isolevel:

  Initial isovalue.

- nx:

  Grid points per axis.

- viewer:

  Where to show the gadget, e.g.
  [`shiny::paneViewer()`](https://rdrr.io/pkg/shiny/man/viewer.html),
  `shiny::dialogViewer("Orbitals")` or
  [`shiny::browserViewer()`](https://rdrr.io/pkg/shiny/man/viewer.html).

## Value

The NGLVieweR widget shown when "Done" is pressed (invisibly).

## Examples

``` r
if (FALSE) { # \dontrun{
orbitalGadget(mf)
} # }
```
