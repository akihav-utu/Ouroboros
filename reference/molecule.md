# Molecules

Ouroboros keeps a molecule as a data frame of atoms, one row per atom,
with the columns `symbol` (element symbol), `x`, `y`, `z` (Angstrom),
`label` (atom label, e.g. PySCF's `atom_symbol()`, which may be `"H1"`
or `"X-H"`), `formal_charge` and `ghost` (ghost atoms: basis functions
without a nucleus, written `"X-H"` or `"ghost-H"` in PySCF). The
attributes `bonds` (a data frame with the columns `from`, `to`, `order`;
atoms are numbered by row, i.e. 1-based) and `title` complete it. The
class is `ouroboros_molecule`.

## Usage

``` r
molecule(
  symbol,
  x,
  y,
  z,
  label = symbol,
  formal_charge = 0L,
  ghost = FALSE,
  bonds = NULL,
  title = ""
)
```

## Arguments

- symbol:

  Element symbols (case-insensitive; normalised to e.g. `"Cl"`) or
  atomic numbers. PySCF ghost labels (`"X-H"`, `"ghost-H"`) give the
  element with `ghost = TRUE`.

- x, y, z:

  Cartesian coordinates in Angstrom.

- label:

  Atom labels; defaults to `symbol`.

- formal_charge:

  Formal charges of the atoms (integers).

- ghost:

  Ghost atoms (logical); also set from ghost labels in `symbol`.

- bonds:

  `NULL` or a data frame (or two- or three-column matrix) of `from`,
  `to` and `order` (1 single, 2 double, 3 triple, 4 aromatic).

- title:

  Title (first line of SDF, comment line of XYZ).

## Value

An `ouroboros_molecule`.

## Details

`molecule()` builds one from vectors;
[`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
converts other objects.

## See also

[`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md),
[`as_atom()`](https://akihav-utu.github.io/Ouroboros/reference/as_atom.md),
[`write_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md),
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md).

## Examples

``` r
water <- molecule(c("O", "H", "H"),
                  x = c(0, 0, 0), y = c(0, 0.7572, -0.7572),
                  z = c(0.1173, -0.4692, -0.4692), title = "water")
water
#> <ouroboros_molecule> water: H2O, 3 atoms, no bonds
#>  symbol x       y       z label formal_charge ghost
#>       O 0  0.0000  0.1173     O             0 FALSE
#>       H 0  0.7572 -0.4692     H             0 FALSE
#>       H 0 -0.7572 -0.4692     H             0 FALSE
as_atom(water)
#> [1] "O 0.000000 0.000000 0.117300; H 0.000000 0.757200 -0.469200; H 0.000000 -0.757200 -0.469200"
```
