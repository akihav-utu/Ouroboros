# Guess bonds from interatomic distances

Two atoms are bonded when their distance is below `tolerance` times the
sum of their covalent radii (PySCF's `pyscf.data.radii.COVALENT`, from
Cordero et al. 2008). All guessed bonds have order 1. PySCF molecules
carry no bonds, so this is used when a `Mole` is drawn.

## Usage

``` r
guess_bonds(x, tolerance = 1.2)
```

## Arguments

- x:

  Anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts.

- tolerance:

  Scale factor for the sum of covalent radii.

## Value

The molecule with its `bonds` attribute replaced.

## References

B. Cordero, V. Gomez, A. E. Platero-Prats, M. Reves, J. Echeverria, E.
Cremades, F. Barragan and S. Alvarez, Covalent radii revisited, Dalton
Trans. 2008, 2832.
[doi:10.1039/b801115j](https://doi.org/10.1039/b801115j)

## Examples

``` r
water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                  c(0.1173, -0.4692, -0.4692))
attr(guess_bonds(water), "bonds")
#>   from to order
#> 1    1  2     1
#> 2    1  3     1
```
