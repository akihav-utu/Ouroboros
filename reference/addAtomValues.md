# Colour atoms by values

Colours the atoms of a molecule in the widget by one value per atom,
such as Mulliken charges
([`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md))
or spin populations
([`spin_populations()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md)),
and optionally labels them with the values. The colours are computed in
R with `grDevices::colorRamp(palette)`, as in
[`NGLVieweR::colorByValue()`](https://rdrr.io/pkg/NGLVieweR/man/colorByValue.html)
(which colours whole residues), and applied with a per-atom NGL colour
scheme.

## Usage

``` r
addAtomValues(
  NGLVieweR,
  values,
  structure = 1,
  representation = "ball+stick",
  palette = c("red", "white", "blue"),
  domain = NULL,
  labels = TRUE,
  digits = 2,
  hide = TRUE,
  na_color = "grey",
  param = list(),
  label_param = list()
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- values:

  One number per atom, in the order of the molecule.

- structure:

  Which NGLVieweR structure (molecule) to colour, counting from 1.

- representation:

  NGL representation for the coloured atoms.

- palette:

  Colours from the lowest to the highest value; the default gives red
  for negative and blue for positive charges.

- domain:

  Values at the ends of the palette; by default symmetric around 0,
  `c(-m, m)` with `m = max(abs(values))`.

- labels:

  Label the atoms with the values.

- digits:

  Decimal places of the labels.

- hide:

  Hide the structure's other representations.

- na_color:

  Colour for `NA` values.

- param, label_param:

  Further NGL parameters for the representation and for the labels.
  Labels are 0.5 Angstrom high by default
  (`list(radiusType = "size", radiusSize = 0.5)`); e.g.
  `label_param = list(radiusSize = 0.3, color = "grey20")`.

## Value

The widget.

## Examples

``` r
if (FALSE) { # \dontrun{
mf <- RPySCF::scf_RHF(RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692;
                                      H 0 -0.7572 -0.4692", verbose = 0))
mf$kernel()
NGLVieweR_mole(mf) |> addAtomValues(atomic_charges(mf))
} # }
```
