# Read and write Gaussian cube files

Cube files hold values on a 3-D grid (orbitals, densities, potentials)
and the atoms. They are written by PySCF's `pyscf.tools.cubegen` (see
[`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md))
and by most other quantum chemistry programs. `read_cube()` returns the
grid in Bohr, as in the file (cubes in Angstrom, flagged by negative
grid counts, are converted), and the atoms as an `ouroboros_molecule` in
Angstrom. Cubes with several orbitals (negative atom count) give a 4-D
`data` array.

## Usage

``` r
read_cube(x)

write_cube(x, file = NULL, digits = 5)
```

## Arguments

- x:

  For `read_cube()`: a file path or the file contents. For
  `write_cube()`: an `ouroboros_cube`.

- file:

  `NULL` to return the text, or a file path to write.

- digits:

  Significant digits of the values (5 as in PySCF; fewer gives smaller
  files for the viewer).

## Value

`read_cube()`: an `ouroboros_cube`, a list with `comment`, `origin`
(Bohr), `axes` (3 x 3, rows are the voxel vectors in Bohr), `n` (grid
points per axis), `data` (array `[n1, n2, n3]` or `[n1, n2, n3, k]`),
`values` (orbital numbers for multi-orbital cubes) and `molecule`.
`write_cube()`: the text (invisibly when `file` is given).

## Details

Cubes on the same grid can be combined with arithmetic, e.g.
`cube_ab - cube_a - cube_b` for a difference density.
