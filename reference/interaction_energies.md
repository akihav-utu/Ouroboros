# Ligand-residue interaction energies

`interaction_energies()` computes, for each residue of a
[`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
result, the interaction energy with the ligand: \$\$E\_{int} = E(LR) -
E(L) - E(R)\$\$ from DFT (or HF) with PySCF ('RPySCF'), on the fragments
of
[`site_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/site_fragments.md)
(each capped with hydrogens, with the site's hydrogens). With
`counterpoise = TRUE` the monomers are computed in the basis of the pair
(ghost atoms; Boys-Bernardi), which removes the basis set superposition
error. Dispersion, which DFT misses and which dominates stacking (e.g.
with Trp), is added as D4 (Python package `dftd4`); it needs no
counterpoise correction.

## Usage

``` r
interaction_energies(
  site,
  residues = NULL,
  xc = "b3lyp",
  basis = "def2-svp",
  dispersion = c("d4", "none"),
  counterpoise = TRUE,
  density_fit = TRUE,
  eps = NULL,
  conv_tol = 1e-09,
  verbose = TRUE
)
```

## Arguments

- site:

  A
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  result.

- residues:

  Residues to compute: names as in
  [`site_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/site_fragments.md)
  (`"ASP128:A"`), `"chain:resno"` strings or residue numbers; default
  all.

- xc:

  Exchange-correlation functional (PySCF name), or `"hf"`.

- basis:

  Basis set.

- dispersion:

  `"d4"` (the D4 correction for `xc`) or `"none"`.

- counterpoise:

  Counterpoise correction.

- density_fit:

  Density fitting (much faster; small error).

- eps:

  Dielectric constant for PCM screening, or `NULL` (gas phase).

- conv_tol:

  SCF convergence threshold (Hartree).

- verbose:

  Print progress.

## Value

A data frame, one row per residue: `residue`, `chain`, `resno`,
`resname`, `distance` (minimum to the ligand, Angstrom), `charge`,
`e_int` (kJ/mol, total), `e_scf` (the SCF part), `e_disp` (D4 part) and
`seconds`. Attribute `method`.

## Details

The energies are gas-phase values: between charged fragments (an Asp and
a carboxylate ligand) they are dominated by the unscreened Coulomb
interaction. `eps` screens them with a polarisable continuum (PCM) of
that dielectric constant (about 4 for a protein interior). The values
are a pairwise picture: cooperativity, desolvation and entropy are not
included.

Computing time grows quickly with size: three SCF runs per residue (two
without counterpoise). On a laptop (8 threads) one biotin-Asp pair (45
atoms) at B3LYP/def2-SVP with density fitting took about 2 minutes, so
all 16 residues of the biotin site take about half an hour. Start with a
few `residues`; the progress messages give an estimate of the time left.

## References

S. F. Boys and F. Bernardi, The calculation of small molecular
interactions by the differences of separate total energies. Some
procedures with reduced errors, Mol. Phys. 19, 553 (1970).
[doi:10.1080/00268977000101561](https://doi.org/10.1080/00268977000101561)

E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C.
Bannwarth and S. Grimme, A generally applicable atomic-charge dependent
London dispersion correction, J. Chem. Phys. 150, 154122 (2019).
[doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222)

## Examples

``` r
if (FALSE) { # \dontrun{
sav <- rcsb_structure("3RY2")
site <- binding_site(sav, "BTN", cutoff = 4)
ie <- interaction_energies(site, residues = c("SER27:A", "TRP79:A"))
plot_interactions(ie)
NGLVieweR_structure(sav, color = "lightgrey") |> addBindingSite(site, values = ie)
} # }
```
