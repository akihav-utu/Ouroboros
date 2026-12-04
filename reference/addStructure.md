# Add a structure to a widget

Adds a second structure, e.g. the moved structure of an
[`align_structures()`](https://akihav-utu.github.io/Ouroboros/reference/align_structures.md)
result, to a widget from
[`NGLVieweR_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md).

## Usage

``` r
addStructure(
  NGLVieweR,
  x,
  representation = "cartoon",
  color = NULL,
  ligands = TRUE,
  param = list(),
  max_deviation = 3,
  name = NULL,
  material = "default"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- x:

  An `ouroboros_structure`, an `ouroboros_alignment` (its moved
  structure), or a file path or text.

- representation:

  NGL representation of the polymer.

- color:

  NGL colour scheme or a colour name; `"plddt"` (AlphaFold DB colours)
  and, for alignments, `"deviation"` (Calpha distance, white 0 A to red
  `max_deviation` A) are also accepted. By default AlphaFold models are
  coloured by pLDDT and other structures by chain.

- ligands:

  Show ligands as ball-and-stick.

- param:

  Further NGL parameters of the representation.

- max_deviation:

  Upper end of the deviation colour scale (Angstrom).

- name:

  Name of the NGL component.

- material:

  Material preset, see
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md).

## Value

The widget.
