# Scale a crystal uniformly

Multiplies the cell vectors and all atom positions by one factor (a
uniform strain that keeps the fractional coordinates), e.g. for the
points of an equation of state
([`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md)).

## Usage

``` r
scale_cell(x, factor = NULL, volume = NULL)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute).

- factor:

  Factor for the lengths (lattice constants).

- volume:

  Instead of `factor`: the new volume of the (super)cell (Angstrom^3).

## Value

The scaled crystal.

## See also

[`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md),
[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
si <- primitive_cell(read_cif(f, expand = "cell"))
attr(scale_cell(si, 1.01), "cell")$a / attr(si, "cell")$a
#> [1] 1.01
```
