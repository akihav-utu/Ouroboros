# Rotate and translate a structure

Applies \\p' = R p + t\\ to every atom of a structure, e.g. to move a
crystal structure into the frame of a molecule placed with
[`align_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/align_molecule.md):
with that function's `rotation` `R` and `translation` `t`,
`inverse = TRUE` applies \\R^T (p - t)\\, which takes the reference into
the molecule's original frame.

## Usage

``` r
transform_structure(
  x,
  rotation = diag(3),
  translation = c(0, 0, 0),
  inverse = FALSE
)
```

## Arguments

- x:

  An `ouroboros_structure` (or anything
  [`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)
  accepts).

- rotation:

  3 x 3 rotation matrix.

- translation:

  Translation vector (Angstrom).

- inverse:

  Apply the inverse transformation.

## Value

The moved structure (PDB format).
