# Hydrogen bonds of a molecule

Finds hydrogen bonds D-H...A from the geometry: a hydrogen covalently
bonded to a donor atom D, and an acceptor atom A that is not bonded to
D, with the H...A distance at most `max_distance` and the D-H...A angle
at least `min_angle`. The default limits (2.5 Angstrom, 120 degrees) are
common geometric criteria; for weak C-H...O contacts add `"C"` to
`donors`.

## Usage

``` r
hydrogen_bonds(
  x,
  max_distance = 2.5,
  min_angle = 120,
  donors = c("N", "O", "F"),
  acceptors = c("N", "O", "F"),
  between = NULL
)
```

## Arguments

- x:

  A molecule (anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts); bonds are guessed when missing.

- max_distance:

  Largest H...A distance (Angstrom).

- min_angle:

  Smallest D-H...A angle (degrees).

- donors, acceptors:

  Elements of donor and acceptor atoms.

- between:

  Optional: only hydrogen bonds between groups of atoms, e.g. two
  molecules of a complex. A list of atom-index vectors (see
  [`molecule_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_fragments.md));
  donor and acceptor must be in different groups.

## Value

A data frame with one row per hydrogen bond: atom numbers `donor`,
`hydrogen`, `acceptor` (1-based), `label` (from the atom labels), the
distances `d_DA` and `d_HA` (Angstrom) and `angle` (degrees), sorted by
`d_HA`.

## Examples

``` r
# water dimer
w2 <- molecule(c("O", "H", "H", "O", "H", "H"),
               c(-1.551, -1.934, -0.600, 1.351, 1.680, 1.680),
               c(-0.115, 0.763, 0.040, 0.112, -0.355, -0.355),
               c(0, 0, 0, 0, -0.759, 0.759))
hydrogen_bonds(w2)
#>   donor hydrogen acceptor   label     d_DA     d_HA    angle
#> 1     1        3        4 O-H...O 2.910865 1.952328 172.8565
```
