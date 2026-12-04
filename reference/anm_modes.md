# Elastic network normal modes of a protein

`anm_modes()` computes the normal modes of the anisotropic network model
(ANM): the Calpha atoms are joined by identical springs (force constant
`gamma`) when closer than `cutoff`, and the Hessian of this network is
diagonalised. The six zero modes (rotations and translations) are
dropped. The slowest modes describe the large, collective motions of a
protein (hinge and domain motions) and need seconds, not hours, of
computing time.

## Usage

``` r
anm_modes(
  x,
  cutoff = 15,
  gamma = 1,
  chains = NULL,
  n_modes = 20,
  altloc = "first"
)
```

## Arguments

- x:

  An `ouroboros_structure`, or a file path or text.

- cutoff:

  Spring cutoff distance (Angstrom); 15 is usual for the ANM.

- gamma:

  Spring force constant (arbitrary units; scales the eigenvalues only).

- chains:

  Chains to include (default all).

- n_modes:

  Number of slowest modes to keep.

- altloc:

  Passed to
  [`structure_atoms()`](https://akihav-utu.github.io/Ouroboros/reference/structure_atoms.md).

## Value

An `anm_modes` list: `eigenvalues` (`n_modes`, ascending), `modes`
(array `[mode, residue, xyz]`, unit vectors), `residues` (data frame
`chain`, `resno`, `icode`, `resname`, `x`, `y`, `z`, `b`, `msf`,
`b_predicted`), `correlation` (Pearson, predicted vs crystallographic
B), `cutoff`, `gamma`, and `structure` and `atoms` (without water; for
the animation).

## Details

The mean-square fluctuation of each Calpha atom, summed over all modes,
is proportional to its predicted B-factor; `anm_modes()` scales it to
the crystallographic B-factors by least squares and reports their
correlation. A correlation of about 0.5-0.7 is usual. It is lower when
the structure holds only part of an oligomer (residues at the missing
interfaces seem too free) or when its B-factors are poorly determined:
for streptavidin, 3RY2 (two subunits, 0.95 A) gives r = 0.75 and 1STP
(one subunit, 2.6 A) 0.16. For AlphaFold models the B-factor column
holds pLDDT, so the comparison does not apply.

Show a mode with
[`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md),
the fluctuations with
[`plot_fluctuations()`](https://akihav-utu.github.io/Ouroboros/reference/plot_fluctuations.md).

## References

A. R. Atilgan, S. R. Durell, R. L. Jernigan, M. C. Demirel, O. Keskin
and I. Bahar, Anisotropy of fluctuation dynamics of proteins with an
elastic network model, Biophys. J. 80, 505 (2001).
[doi:10.1016/S0006-3495(01)76033-X](https://doi.org/10.1016/S0006-3495%2801%2976033-X)

## Examples

``` r
if (FALSE) { # \dontrun{
sav <- rcsb_structure("3RY2")       # streptavidin with biotin
anm <- anm_modes(sav)
anm
plot_fluctuations(anm)
NGLVieweR_structure(sav, representation = NULL) |> addNormalMode(anm, mode = 1)
} # }
```
