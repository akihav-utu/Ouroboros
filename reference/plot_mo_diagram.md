# Molecular orbital correlation diagram

Draws the classical molecular orbital (MO) diagram of a PySCF result
with 'ggplot2': the orbital levels of the molecule in the middle and,
optionally, the levels of one or two fragments (atoms or groups of
atoms) at the sides, joined by dashed correlation lines to the molecular
orbitals they contribute to. Electrons are drawn as half arrows on the
levels (Hund's rule within degenerate sets); degenerate orbitals are
stacked closely and coloured by component (px, py, pz; πx, πy).

## Usage

``` r
plot_mo_diagram(
  mf,
  fragments = NULL,
  unit = c("eV", "Hartree"),
  virtuals = c("valence", "all"),
  n_virtual = 3,
  core_cutoff = -5,
  threshold = 0.02,
  degenerate = c("stack", "side"),
  separate = FALSE,
  labels = TRUE,
  electrons = TRUE,
  annotate = FALSE,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- mf:

  A converged PySCF mean-field object (RHF, ROHF, UHF, RKS, ...).

- fragments:

  `NULL`, or a list of one or two vectors of atom numbers (row numbers
  of the molecule), drawn on the left and the right. List names are the
  column titles, e.g. `list(O = 1, H2 = 2:3)`.

- unit:

  `"eV"` or `"Hartree"`.

- virtuals:

  `"valence"` (default) or `"all"`; see Details.

- n_virtual:

  With `virtuals = "all"`, the number of virtual orbitals shown per
  column.

- core_cutoff:

  Orbitals below this energy (Hartree) are left out (the core).

- threshold:

  Smallest share of a molecular orbital that gets a correlation line.

- degenerate:

  `"stack"` (degenerate orbitals drawn closely on top of each other) or
  `"side"` (side by side).

- separate:

  Move levels that are too close to draw apart, keeping their order. The
  true energies are then given in a caption and in the hover text.
  Default `FALSE`: every level at its exact energy.

- labels:

  Label the orbitals.

- electrons:

  Draw the electrons.

- annotate:

  Add HOMO/LUMO and bonding character at the right.

- interactive:

  Return an interactive 'plotly' version (via
  [`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html))
  with hover texts, instead of the ggplot. The default is
  `getOption("Ouroboros.interactive", FALSE)`, so a document can switch
  all plots with `options(Ouroboros.interactive = TRUE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`). The
attribute `"levels"` holds the levels drawn: column, orbital number,
label, component, energy (Hartree), occupation and overlap population.

## Details

- **Fragment levels.** A fragment of one atom is computed as the free
  atom with spherically averaged occupations (UHF in its ground-state
  spin, the open subshell's electrons spread evenly over its 2l+1
  orbitals, levels the occupation-weighted mean of the alpha and beta
  orbital energies), so that 2p stays degenerate. Atoms with more than
  one open subshell (e.g. Cr) are not supported. A fragment of several
  atoms is computed with RHF (ROHF for an odd number of electrons). All
  fragments use the molecule's basis and geometry.

- **Correlation lines.** Each molecular orbital is written exactly in
  the combined set of fragment orbitals; the Mulliken gross population
  of a fragment orbital is its share of the molecular orbital (the
  shares add up to 1). A line is drawn for every share of at least
  `threshold`, and a fragment level outside the displayed set is added
  when it has such a share. Line colour follows the component of a
  degenerate set; otherwise it is darker for larger shares.

- **Valence orbitals.** With `virtuals = "valence"` the diagram shows,
  as in textbooks, the occupied orbitals and as many virtual orbitals as
  a minimal basis of free-atom orbitals leaves over. They are chosen by
  their weight in the space of the free atoms' occupied orbitals, so
  diffuse, Rydberg-like virtuals are skipped even when they lie lower.
  `virtuals = "all"` shows the lowest `n_virtual` virtuals of every
  column instead.

- **Annotations.** `annotate = TRUE` marks the HOMO and LUMO and, with
  fragments, the character of each valence orbital at the right:
  bonding, nonbonding or antibonding from the overlap population between
  the two fragments (or a fragment and the rest of the molecule),
  computed in the minimal basis of free-atom orbitals and counted as if
  the orbital were doubly occupied; \|q\| \< 0.1 is nonbonding.

- **Open shells.** Restricted open-shell results (ROHF, ROKS) are drawn
  like closed-shell ones, with single electrons where the occupation is
  1 (the textbook O2 diagram). Unrestricted results (UHF, UKS) get an
  alpha and a beta column and take no fragments.

Symmetry labels (e.g. 2a1, 1b2, 1σg) are shown when the molecule was
built with `symmetry = TRUE`; sigma and pi labels are used for linear
molecules. Labels of the middle column sit under the right end of their
level; a label crowded by a neighbouring level moves out to the right
with a diagonal leader.

## See also

[`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md)
for a plain level diagram,
[`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md).

## Examples

``` r
if (FALSE) { # \dontrun{
library(RPySCF)
mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
             basis = "sto-3g", symmetry = TRUE, verbose = 0)
mf <- scf_RHF(mol)
mf$kernel()
plot_mo_diagram(mf, fragments = list(O = 1, H2 = 2:3), unit = "Hartree",
                annotate = TRUE)

# an interactive version for web pages
plot_mo_diagram(mf, fragments = list(O = 1, H2 = 2:3), interactive = TRUE)

# triplet O2: ROHF gives the textbook diagram with the atoms at the sides
o2 <- gto_M(atom = "O 0 0 0; O 0 0 1.2075", basis = "6-31g", spin = 2,
            symmetry = TRUE, verbose = 0)
rohf <- pyscf_import("scf")$ROHF(o2)
rohf$kernel()
plot_mo_diagram(rohf, fragments = list(O = 1, O = 2), unit = "Hartree")
} # }
```
