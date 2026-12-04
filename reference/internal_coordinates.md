# Bond lengths, angles and dihedral angles

Internal coordinates of a molecule, of a PySCF result, or of every frame
of a trajectory (e.g. a
[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
result), for given atoms (numbered from 1 in the order of the molecule).

## Usage

``` r
internal_coordinates(x, bonds = NULL, angles = NULL, dihedrals = NULL)
```

## Arguments

- x:

  An `ouroboros_molecule`, anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts (a PySCF `Mole` or mean-field object, ...), a list of
  molecules, or a
  [`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
  result (its `frames` are used).

- bonds, angles, dihedrals:

  Lists of atom numbers: pairs for bond lengths, triples for angles (the
  middle atom is the vertex) and quadruples for dihedral angles; or
  matrices with one row per coordinate. Names of the list elements (or
  row names) name the results; default names are like `"r1-2"`,
  `"a1-2-3"` and `"d1-2-3-4"`.

## Value

For one molecule, a named numeric vector (Angstrom and degrees); for
several, a data frame with a column `step` and one column per
coordinate.

## Examples

``` r
w <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
              c(0.1173, -0.4692, -0.4692))
internal_coordinates(w, bonds = list(r1 = c(1, 2), r2 = c(1, 3)),
                     angles = list(angle = c(2, 1, 3)))
#>          r1          r2       angle 
#>   0.9577756   0.9577756 104.4798388 
```
