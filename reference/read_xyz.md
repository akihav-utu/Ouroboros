# Read and write XYZ files

XYZ files hold one or more frames: the number of atoms, a comment line,
then one line per atom with the element symbol (or atomic number) and x,
y, z in Angstrom. NGL has no XYZ reader, so XYZ input is shown by
converting it to SDF (see
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)).

## Usage

``` r
read_xyz(x, frame = 1)

write_xyz(x, file = NULL, comment = NULL)
```

## Arguments

- x:

  For `read_xyz()`: a file path or the file contents. For `write_xyz()`:
  anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts, or a list of molecules (written as frames).

- frame:

  Frame to read (1-based), or `NULL` for a list of all frames.

- file:

  `NULL` to return the text, or a file path to write.

- comment:

  Comment line; defaults to the molecule's `title`.

## Value

`read_xyz()`: an `ouroboros_molecule` (the comment line is its `title`),
or a list of them. `write_xyz()`: the text (invisibly when `file` is
given).

## Examples

``` r
xyz <- "3\nwater\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692"
read_xyz(xyz)
#> <ouroboros_molecule> water: H2O, 3 atoms, no bonds
#>  symbol x       y       z label formal_charge ghost
#>       O 0  0.0000  0.1173     O             0 FALSE
#>       H 0  0.7572 -0.4692     H             0 FALSE
#>       H 0 -0.7572 -0.4692     H             0 FALSE
cat(write_xyz(read_xyz(xyz)))
#> 3
#> water
#> O       0.00000000     0.00000000     0.11730000
#> H       0.00000000     0.75720000    -0.46920000
#> H       0.00000000    -0.75720000    -0.46920000
```
