# PySCF periodic cells from crystals

`pyscf_cell()` builds a PySCF periodic `Cell` (`pyscf.pbc.gto.Cell`, via
'RPySCF') from a crystal read with
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
or
[`cod_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md):
the atoms of the unit cell (or of the supercell, with `cells` in
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md))
and the lattice vectors. Molecules that
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
has joined across the cell faces are fine, since PySCF treats atoms
modulo the lattice. The default basis and pseudopotential are PySCF's
usual starting point for periodic DFT (GTH, valence only); use e.g.
`basis = "gth-dzvp"` for production. Run SCF with
`RPySCF::pbc_dft_RKS()` or `pyscf_import("pbc.dft")$RKS(cell)`, with
k-points from `cell$make_kpts(c(n1, n2, n3))`.

## Usage

``` r
pyscf_cell(x, basis = "gth-szv", pseudo = "gth-pade", charge = NULL, ...)

# S3 method for class 'pyscf.pbc.gto.cell.Cell'
as_molecule(x, ...)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute,
  `expand = "molecules"` or `"cell"`), or a CIF file or text.

- basis, pseudo:

  Basis set and pseudopotential (PySCF names).

- charge:

  Total charge; defaults to the sum of the formal charges.

- ...:

  Further `Cell` attributes for `pyscf.pbc.gto.M()`, e.g.
  `verbose = 0L`, `mesh = c(25L, 25L, 25L)`, `spin`, `ke_cutoff`.

## Value

A built PySCF `Cell`.

## Details

[`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
on a PySCF `Cell` returns the atoms with the attribute `cell` (from
`cell$lattice_vectors()`), so
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md)
shows a PySCF cell directly.

## See also

[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md),
[`pubchem_mole()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_mole.md).

## Examples

``` r
if (FALSE) { # \dontrun{
f <- system.file("extdata", "cod", "9011997.cif", package = "Ouroboros")
cell <- pyscf_cell(read_cif(f, expand = "cell"), verbose = 0L)  # diamond, 8 atoms
mf <- RPySCF::pyscf_import("pbc.dft")$RKS(cell, xc = "lda,vwn")
mf$kernel()
NGLVieweR_crystal(cell)
} # }
```
