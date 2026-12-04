# Hartree-Fock for small molecules: energies, orbitals, geometries and spin

These examples show the Hartree-Fock (HF) method with very small
molecules. Each calculation takes a second or less, so the whole
document renders in well under a minute.

1.  [Hydrogen molecule](#sec-h2-first): a first HF calculation, orbital
    energies, occupations and the classical MO diagram.
2.  [H₂ potential energy curve](#sec-h2-curve): the energy as a function
    of the H-H distance, its minimum and the equilibrium bond length.
3.  [Water: energy and basis set](#sec-basis-sets): how the energy
    converges towards the HF limit as the basis grows.
4.  [Water: orbitals, charges and polarity](#sec-water-orbitals): HOMO,
    LUMO and the gap, Mulliken charges and the dipole moment.
5.  [Water: geometry optimisation](#sec-geomopt): from a poor start to
    the minimum with geomeTRIC and PyBerny, compared with experiment.
6.  [Roothaan-Hall equations by hand](#sec-roothaan-hall): what the
    equations are, and the SCF loop written in R using only integrals
    from PySCF.
7.  [Electron spin: unrestricted HF](#sec-uhf): alpha and beta
    electrons, open-shell O₂, spin contamination, and H₂ dissociation.

The 3D views are NGLVieweR widgets: drag to rotate, scroll to zoom,
right drag to rotate in the screen plane, and press `r` (after a click
on the viewer) to reset the view. The graphs are plotly: hover for
values, drag to zoom, double-click to reset. R code is shown in
blue-edged blocks, its printed output in yellow-edged blocks, and the
narrative as plain text.

Units: energies are in Hartree (Eh, the atomic unit that PySCF returns;
1 Eh = 27.2114 eV = 627.51 kcal/mol), with eV given in parentheses only
where a value is compared with an experimental number quoted in eV.
Distances are in Ångström (Å).

``` r

library(RPySCF)      # PySCF from R
library(Ouroboros)   # viewers and helpers
library(plotly)

scf <- pyscf_import("scf")
fci <- pyscf_import("fci")

# Ouroboros plot functions return ggplot2 figures for papers; here, on a
# web page, they return interactive plotly versions instead
options(Ouroboros.interactive = TRUE)

# Water near its experimental geometry (Å)
water <- "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692"
```

## 1 Hydrogen molecule: a first HF calculation

The smallest closed-shell molecule, H₂ at 0.74 Å (close to the
experimental bond length), in the minimal STO-6G basis: each atom
carries one 1s function, built as a fit of six Gaussians to a
Slater-type 1s orbital. There are two basis functions and therefore two
molecular orbitals.
[`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html) builds the
molecule, [`scf_RHF()`](https://rdrr.io/pkg/RPySCF/man/scf_RHF.html) the
restricted Hartree-Fock object, and
[`kernel()`](https://rdrr.io/r/stats/kernel.html) runs the SCF and
returns the total energy:

``` r

mol_h2 <- gto_M(atom = "H 0 0 0; H 0 0 0.74", basis = "sto-6g", symmetry = TRUE, verbose = 0)
mf_h2  <- scf_RHF(mol_h2)
E_h2   <- mf_h2$kernel()

E_h2               # total energy (Hartree)
```

    [1] -1.125372

``` r

mf_h2$converged    # did the SCF converge?
```

    [1] TRUE

``` r

mf_h2$mo_energy    # orbital energies (Hartree), lowest first
```

    [1] -0.5828887  0.6679409

``` r

mf_h2$mo_occ       # occupation numbers: 2 = doubly occupied, 0 = empty
```

    [1] 2 0

The total energy is the electronic energy plus the repulsion of the two
nuclei ($`1/R`$ in atomic units):

``` r

E_elec <- mf_h2$energy_elec()[[1]]
E_nuc  <- mol_h2$energy_nuc()
knitr::kable(data.frame(part = c("electronic", "nuclear repulsion", "total"),
                        energy = c(E_elec, E_nuc, E_elec + E_nuc)),
             digits = 6, col.names = c("part", "E (Eh)"))
```

| part              |    E (Eh) |
|:------------------|----------:|
| electronic        | -1.840477 |
| nuclear repulsion |  0.715104 |
| total             | -1.125372 |

Table 1.1: Electronic energy, nuclear repulsion and total energy of H₂
(RHF/STO-6G, 0.74 Å).

[`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md)
collects the same orbital information in one table
([Table 1.2](#tbl-h2-orbitals)):

``` r

knitr::kable(mo_table(mf_h2)[, c("orbital", "label", "energy", "occupation")], digits = 4,
             row.names = FALSE, col.names = c("orbital", "label", "energy (Eh)", "occupation"))
```

| orbital | label | energy (Eh) | occupation |
|--------:|:------|------------:|-----------:|
|       1 | HOMO  |     -0.5829 |          2 |
|       2 | LUMO  |      0.6679 |          0 |

Table 1.2: Orbitals of H₂ from
[`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md)
(RHF/STO-6G): energy (Eh) and occupation.

The columns of `mo_coeff` are the orbitals as combinations of the two 1s
functions. By symmetry the coefficients have equal size: the bonding
orbital is the in-phase sum and the antibonding orbital is the
out-of-phase difference, normalised with the overlap
$`S = \langle 1s_A | 1s_B \rangle`$ as $`c = 1/\sqrt{2(1 \pm S)}`$:

``` r

C_h2 <- mf_h2$mo_coeff
dimnames(C_h2) <- list(c("1s(A)", "1s(B)"), c("orbital 1", "orbital 2"))
C_h2
```

          orbital 1 orbital 2
    1s(A) 0.5488658  1.212198
    1s(B) 0.5488658 -1.212198

``` r

S_AB <- mol_h2$intor("int1e_ovlp")[1, 2]
c(S = S_AB, bonding = 1 / sqrt(2 * (1 + S_AB)), antibonding = 1 / sqrt(2 * (1 - S_AB)))
```

              S     bonding antibonding
      0.6597307   0.5488658   1.2121981 

### 1.1 The molecular orbital diagram

The classical diagram puts the 1s level of each atom on either side and
the molecular orbitals in the middle.
[`plot_mo_diagram()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_diagram.md)
draws it from the SCF result: the `fragments` argument names the atoms
(or groups of atoms) for the side columns, whose levels come from a
free-atom calculation in the same basis, and the dashed lines join each
molecular orbital to the fragment orbitals it is built from
([Figure 1.1](#fig-h2-diagram)). Hover over a level for its energy and
composition.

``` r

plot_mo_diagram(mf_h2, fragments = list(H = 1, H = 2), unit = "Hartree", annotate = TRUE)
```

Figure 1.1: Molecular orbital diagram of H₂ (RHF/STO-6G, 0.74 Å): the 1s
levels of the free H atoms on the sides, the bonding σ_(g) and
antibonding σ_(u) orbitals in the middle; dashed lines join each
molecular orbital to the atomic orbitals it is built from.

The 1s level of a single hydrogen atom in the same basis comes from a
one-electron UHF calculation, and the orbital energies of H₂ from the
result above:

``` r

mf_H  <- scf$UHF(gto_M(atom = "H 0 0 0", basis = "sto-6g", spin = 1, verbose = 0))
E_H   <- mf_H$kernel()
e_1s  <- as.vector(mf_H$mo_energy)[1]        # alpha 1s orbital energy (= E_H for one electron)
eps   <- as.vector(mf_h2$mo_energy)
occ   <- as.vector(mf_h2$mo_occ)
c(e_1s = e_1s, sigma_g = eps[1], sigma_u = eps[2])
```

          e_1s    sigma_g    sigma_u
    -0.4710391 -0.5828887  0.6679409 

The two electrons of H₂ both go into $`\sigma_g`$, which lies 0.112 Eh
below the atomic 1s level. The empty $`\sigma_u^*`$ lies 1.139 Eh above
it, so it is raised more than the bonding orbital is lowered, as the
overlap in the normalisation $`1/\sqrt{2(1 \pm S)}`$ predicts.

The total energy is *not* twice the orbital energy plus
$`E_\mathrm{nuc}`$. Each orbital energy already contains the full
repulsion with the other electron, so the sum of orbital energies counts
the electron-electron repulsion twice. The HF energy is
$`E_\mathrm{elec} = \tfrac12 \sum_i n_i (\varepsilon_i + h_{ii})`$, with
$`h_{ii}`$ the one-electron (kinetic + nuclear attraction) energy of
orbital $`i`$:

``` r

h_mo <- t(mf_h2$mo_coeff) %*% mf_h2$get_hcore() %*% mf_h2$mo_coeff
c(sum_occ_eps     = sum(occ * eps),
  E_elec_from_eps = 0.5 * sum(occ * (eps + diag(h_mo))),
  E_elec_pyscf    = E_elec)
```

        sum_occ_eps E_elec_from_eps    E_elec_pyscf
          -1.165777       -1.840477       -1.840477 

The molecule is bound: $`2E(\mathrm{H}) - E(\mathrm{H_2})`$ = 0.1833 Eh
in this minimal basis, against the measured dissociation energy of
0.1745 Eh (4.75 eV). The good agreement is fortuitous. The STO-nG basis
sets use a hydrogen 1s exponent $`\zeta = 1.24`$, chosen to suit
molecules; for the free atom the best value is $`\zeta = 1`$. The STO-6G
atom therefore lies 0.029 Eh above the exact $`-0.5`$ Eh (a Slater 1s
function with $`\zeta = 1.24`$ gives $`\zeta^2/2 - \zeta = -0.4712`$
Eh), which exaggerates the binding. HF itself, on the other hand,
underbinds (about 0.134 Eh at the HF limit) because it lacks electron
correlation.

**STO-3G or STO-6G?** Six Gaussians reproduce the Slater 1s function
better than three, so every total energy goes down. The basis is still
minimal, though, with one fixed function per atom, so the binding energy
hardly changes ([Table 1.3](#tbl-h2-sto-ng)):

``` r

knitr::kable(do.call(rbind, lapply(c("STO-3G", "STO-6G"), function(b) {
  e_mol  <- scf_RHF(gto_M(atom = "H 0 0 0; H 0 0 0.74", basis = b, verbose = 0))$kernel()
  e_atom <- scf$UHF(gto_M(atom = "H 0 0 0", basis = b, spin = 1, verbose = 0))$kernel()
  data.frame(basis = b, E_H2 = e_mol, E_H = e_atom, binding = 2 * e_atom - e_mol)
})), digits = 6, col.names = c("basis", "E(H2) (Eh)", "E(H) (Eh)", "2E(H) - E(H2) (Eh)"))
```

| basis  | E(H2) (Eh) | E(H) (Eh) | 2E(H) - E(H2) (Eh) |
|:-------|-----------:|----------:|-------------------:|
| STO-3G |  -1.116759 | -0.466582 |           0.183596 |
| STO-6G |  -1.125372 | -0.471039 |           0.183294 |

Table 1.3: H₂ (0.74 Å) and the H atom in the STO-3G and STO-6G basis
sets: total energies and binding energy (Eh).

Larger gains need more functions per atom, as Section
[3](#sec-basis-sets) shows for water.

**Summary of the example.** RHF/STO-6G converges for H₂ to -1.125372 Eh,
with both electrons in the bonding $`\sigma_g`$ orbital and the
antibonding $`\sigma_u^*`$ empty ([Table 1.2](#tbl-h2-orbitals),
[Figure 1.1](#fig-h2-diagram)). Antibonding raises $`\sigma_u^*`$ more
than bonding lowers $`\sigma_g`$. The sum of the orbital energies is not
the total energy, because it counts the electron-electron repulsion
twice. The binding energy in this minimal basis is close to experiment
only through cancelling errors, and STO-6G changes it little compared
with STO-3G ([Table 1.3](#tbl-h2-sto-ng)).

## 2 Hydrogen molecule: the potential energy curve

Repeating the calculation over a range of H-H distances $`R`$ gives the
potential energy curve $`E(R)`$, the energy that the nuclei feel as a
function of their separation. A small function returns the RHF/STO-6G
energy at one distance:

``` r

E_rhf <- function(R, basis = "sto-6g") {
  m <- gto_M(atom = sprintf("H 0 0 0; H 0 0 %.6f", R), basis = basis, verbose = 0)
  scf_RHF(m)$kernel()
}
curve <- data.frame(R = seq(0.4, 3.0, by = 0.05))
curve$E <- sapply(curve$R, E_rhf)
head(curve, 4)
```

         R          E
    1 0.40 -0.9154256
    2 0.45 -0.9982028
    3 0.50 -1.0531879
    4 0.55 -1.0887379

The grid locates the minimum only to within its spacing. One-dimensional
minimisation of the same function
([`optimize()`](https://rdrr.io/r/stats/optimize.html), Brent’s method)
finds it precisely:

``` r

opt   <- optimize(E_rhf, interval = c(0.5, 1.0), tol = 1e-6)
R_e   <- opt$minimum
E_min <- opt$objective
cat(sprintf("equilibrium distance R_e = %.4f Å, energy E(R_e) = %.6f Eh\n", R_e, E_min))
```

    equilibrium distance R_e = 0.7105 Å, energy E(R_e) = -1.126216 Eh

``` r

cat(sprintf("lowest grid point:  R = %.2f Å, E = %.6f Eh\n",
            curve$R[which.min(curve$E)], min(curve$E)))
```

    lowest grid point:  R = 0.70 Å, E = -1.126100 Eh

``` r

plot_scan(curve, x = "R", methods = c("RHF/STO-6G" = "E"), limits = c("2 E(H)" = 2 * E_H),
          marks = data.frame(x = R_e, y = E_min, label = "minimum from optimize()"),
          colors = c(E = "#2166ac"), point_size = 1.5, xlab = "H-H distance R (Å)")
```

Figure 2.1: Potential energy curve of H₂, RHF/STO-6G. Cross: the minimum
from [`optimize()`](https://rdrr.io/r/stats/optimize.html); dotted: the
energy of two separate H atoms.

The curve ([Figure 2.1](#fig-h2-curve)) has the familiar shape: a steep
repulsive wall at short distance, where the nuclei repel each other, and
a single minimum at $`R_e`$ = 0.711 Å, which is 0.031 Å shorter than the
experimental 0.7414 Å; HF bonds usually come out a little too short. The
depth below $`2E(\mathrm{H})`$ is 0.1841 Eh.

The long-distance end is wrong, however. At 3 Å the two atoms barely
interact, so the energy should be close to $`2E(\mathrm{H})`$ (dotted
line), but RHF is still 0.276 Eh above it and keeps rising. RHF keeps
both electrons in one orbital spread over both atoms, so even at large
distance half of the wave function describes H⁺ + H⁻.
[Section 7.4](#sec-h2-dissociation) shows how unrestricted HF removes
this error.

**Summary of the example.** The RHF/STO-6G potential energy curve of H₂
([Figure 2.1](#fig-h2-curve)) has its minimum at $`R_e`$ = 0.7105 Å,
slightly shorter than the experimental 0.7414 Å, as is usual for HF. At
large distance RHF fails: the energy stays well above that of two H
atoms, because the restricted wave function keeps ionic terms
([Section 7.4](#sec-h2-dissociation)).

## 3 Water: energy and basis set

The molecular orbitals are expanded in a finite set of basis functions,
so the result depends on the basis. HF is variational: a larger basis
can only lower the energy, which approaches the *HF limit*, the HF
energy in a complete basis. Four common basis sets, from small to large:

- **STO-3G**: minimal, one function per occupied atomic orbital (O 1s,
  2s, 2p; H 1s).
- **6-31G**: split valence, two functions of different size for each
  valence orbital, so the orbitals can expand or contract in the
  molecule.
- **cc-pVDZ**: correlation-consistent double zeta, split valence plus
  polarisation functions (d on O, p on H), which let the charge distort
  away from the atomic shapes.
- **cc-pVTZ**: triple zeta with two sets of polarisation functions and
  an f set on O.

Two larger members of the same family, cc-pVQZ and cc-pV5Z, are included
to locate the HF limit:

``` r

bases <- c("STO-3G", "6-31G", "cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z")
basis_scan <- do.call(rbind, lapply(bases, function(b) {
  m  <- gto_M(atom = water, basis = b, verbose = 0)
  t0 <- proc.time()[["elapsed"]]
  e  <- scf_RHF(m)$kernel()
  data.frame(basis = b, functions = m$nao_nr(), energy = e,
             seconds = proc.time()[["elapsed"]] - t0)
}))
```

The cc-pV*X*Z energies converge roughly geometrically with the cardinal
number $`X`$ (3 = T, 4 = Q, 5 = 5),
$`E(X) = E_\mathrm{lim} + a\,e^{-bX}`$. Three consecutive members fix
the three parameters, which gives an estimate of the HF limit:

``` r

e3 <- basis_scan$energy[basis_scan$basis == "cc-pVTZ"]
e4 <- basis_scan$energy[basis_scan$basis == "cc-pVQZ"]
e5 <- basis_scan$energy[basis_scan$basis == "cc-pV5Z"]
E_lim <- cbs_extrapolate(c(e3, e4, e5), X = 3:5, type = "hf")   # three-point formula
basis_scan$error_mEh <- 1000 * (basis_scan$energy - E_lim)
cat(sprintf("estimated HF limit: %.6f Eh\n", E_lim))
```

    estimated HF limit: -76.067987 Eh

``` r

knitr::kable(basis_scan, digits = c(0, 0, 6, 2, 2), row.names = FALSE,
             col.names = c("basis", "functions", "E (Eh)", "time (s)", "E - E(HF limit) (mEh)"))
```

| basis   | functions |    E (Eh) | time (s) | E - E(HF limit) (mEh) |
|:--------|----------:|----------:|---------:|----------------------:|
| STO-3G  |         7 | -74.96302 |     0.02 |               1104.96 |
| 6-31G   |        13 | -75.98397 |     0.03 |                 84.01 |
| cc-pVDZ |        24 | -76.02677 |     0.03 |                 41.22 |
| cc-pVTZ |        58 | -76.05713 |     0.05 |                 10.86 |
| cc-pVQZ |       115 | -76.06479 |     0.28 |                  3.20 |
| cc-pV5Z |       201 | -76.06705 |     2.54 |                  0.94 |

Table 3.1: RHF energy of water in six basis sets: number of basis
functions, total energy, wall-clock time and error relative to the
estimated HF limit.

``` r

E_exact <- -76.438   # approximate exact non-relativistic energy of water (Eh)
basis_scan$set <- ifelse(basis_scan$basis %in% c("cc-pVQZ", "cc-pV5Z"),
                         "added to locate the limit", "the four basis sets")
set_cols <- c("the four basis sets" = "#2166ac", "added to locate the limit" = "grey50")
p_e <- plot_method_comparison(basis_scan, x = "functions", y = "energy", colour = "set",
                              colors = set_cols, label = "basis", x_log = TRUE, lines = FALSE,
                              reference = data.frame(value = c(E_lim, E_exact),
                                                     label = c("HF limit", "exact (approx.)"),
                                                     linetype = c("dashed", "dotted")),
                              ylab = "E (Eh)")
p_err <- plot_method_comparison(basis_scan, x = "functions", y = "error_mEh", colour = "set",
                                colors = set_cols, x_log = TRUE, y_log = TRUE, lines = FALSE,
                                reference = data.frame(value = 1.594, label = "1 kcal/mol",
                                                       linetype = "dotted"),
                                xlab = "number of basis functions",
                                ylab = "E - E(HF limit) (mEh)")
subplot(p_e, style(p_err, showlegend = FALSE), nrows = 2, shareX = TRUE, titleY = TRUE,
        heights = c(0.55, 0.45))
```

Figure 3.1: RHF energy of water against the number of basis functions.
Top: total energy, with the estimated HF limit (dashed) and the
approximate exact non-relativistic energy (red dotted). Bottom: error
relative to the HF limit on a log scale; the dotted line marks 1
kcal/mol. Grey points (cc-pVQZ, cc-pV5Z) were added to locate the limit.

The error falls steeply at first ([Table 3.1](#tbl-basis-scan),
[Figure 3.1](#fig-basis-convergence)): from STO-3G to 6-31G the energy
drops by 1.02 Eh, mostly because a minimal basis cannot describe the
oxygen orbitals properly. Each further step gains less and costs more
functions. Only cc-pV5Z comes within 1 kcal/mol (1.6 mEh, the usual
“chemical accuracy”) of the HF limit.

The upper panel of [Figure 3.1](#fig-basis-convergence) puts this in
proportion. Even the HF limit lies about 0.37 Eh above the exact energy
(red dotted line, an approximate literature value). That gap is the
*correlation energy*, which HF leaves out whatever the basis, because
each electron moves only in the average field of the others. Energy
differences, such as reaction energies, are usually affected much less
than total energies, because much of this error cancels.

**Summary of the example.** The RHF energy of water falls steadily as
the basis grows and approaches the estimated HF limit, -76.067987 Eh
([Table 3.1](#tbl-basis-scan), [Figure 3.1](#fig-basis-convergence)).
Each step gains less, and only cc-pV5Z comes within 1 kcal/mol of the
limit. The remaining 0.37 Eh to the exact energy is the correlation
energy, which HF misses in any basis.

## 4 Water: orbitals, charges and polarity

For properties of water the basis needs polarisation functions, and for
the dipole moment also diffuse functions (functions with small exponents
that describe the outer edge of the charge cloud). aug-cc-pVTZ, the
cc-pVTZ basis with a diffuse function added for each angular momentum,
is a good compromise here: 92 functions and well under a second. The
comparison at the end of the section ([Section 4.4](#sec-basis-choice),
[Table 4.3](#tbl-water-basis-choice)) shows why.

``` r

mol_w <- gto_M(atom = water, basis = "aug-cc-pVTZ", symmetry = TRUE, verbose = 0)   # C2v labels
mf_w  <- scf_RHF(mol_w)
hist_w <- scf_history(mf_w)                # runs the SCF and records each cycle
E_w   <- attr(hist_w, "e_tot")
tab_w <- mo_table(mf_w)
homo  <- tab_w[tab_w$label == "HOMO", ]
lumo  <- tab_w[tab_w$label == "LUMO", ]
gap   <- lumo$energy - homo$energy
dip   <- as.vector(mf_w$dip_moment(unit = "Debye", verbose = 0L))   # x, y, z (Debye)
q_mulliken <- atomic_charges(mf_w)                                   # Mulliken
q_lowdin   <- atomic_charges(mf_w, method = "meta_lowdin")           # meta-Löwdin
```

### 4.1 Results

[Table 4.1](#tbl-water-summary) collects the results, and
[Table 4.2](#tbl-water-charges) gives the charges of all three atoms:

``` r

knitr::kable(data.frame(
  quantity = c("total energy", "SCF cycles", "HOMO energy", "LUMO energy",
               "HOMO-LUMO gap", "dipole moment", "Mulliken charge on O",
               "meta-Löwdin charge on O"),
  value = c(sprintf("%.6f Eh", E_w), nrow(hist_w),
            sprintf("%.4f Eh", homo$energy), sprintf("%.4f Eh", lumo$energy),
            sprintf("%.4f Eh", gap), sprintf("%.3f D (experiment 1.855 D)", sqrt(sum(dip^2))),
            sprintf("%+.3f e", q_mulliken[1]), sprintf("%+.3f e", q_lowdin[1]))),
  col.names = c("quantity", "value"), align = c("l", "r"))
```

| quantity                |                        value |
|:------------------------|-----------------------------:|
| total energy            |                -76.060573 Eh |
| SCF cycles              |                            8 |
| HOMO energy             |                   -0.5103 Eh |
| LUMO energy             |                    0.0294 Eh |
| HOMO-LUMO gap           |                    0.5398 Eh |
| dipole moment           | 1.984 D (experiment 1.855 D) |
| Mulliken charge on O    |                     -0.439 e |
| meta-Löwdin charge on O |                     -0.691 e |

Table 4.1: Water, RHF/aug-cc-pVTZ: energy, orbital energies, dipole
moment and oxygen charge.

``` r

knitr::kable(data.frame(atom = names(q_mulliken), Mulliken = q_mulliken, meta_Lowdin = q_lowdin),
             digits = 3, row.names = FALSE, col.names = c("atom", "Mulliken (e)", "meta-Löwdin (e)"))
```

| atom | Mulliken (e) | meta-Löwdin (e) |
|:-----|-------------:|----------------:|
| O    |       -0.439 |          -0.691 |
| H    |        0.220 |           0.345 |
| H    |        0.220 |           0.345 |

Table 4.2: Atomic charges of water (RHF/aug-cc-pVTZ), Mulliken and
meta-Löwdin (e).

### 4.2 Orbital energies and the HOMO-LUMO gap

[`plot_mo_diagram()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_diagram.md)
without fragments draws the orbital levels of the molecule alone
([Figure 4.1](#fig-water-levels)). With `virtuals = "all"` it shows the
lowest virtual orbitals whatever their character (the default keeps only
valence virtuals, as in textbook diagrams), and `annotate = TRUE` marks
the HOMO and the LUMO; the orbital names are the C_(2v) symmetry labels.
The gap is 0.5398 Eh. The O 1s core orbital, at -20.57 Eh, lies below
`core_cutoff` and is left out.

``` r

plot_mo_diagram(mf_w, unit = "Hartree", virtuals = "all", n_virtual = 3, annotate = TRUE)
```

Figure 4.1: Orbital energy levels of water (RHF/aug-cc-pVTZ) with C_(2v)
symmetry labels: the occupied valence orbitals and the three lowest
virtual orbitals, with the HOMO and the LUMO marked; the O 1s core level
is left out.

**Koopmans’ theorem.** Within HF, removing an electron from orbital
$`i`$ without letting the others relax costs $`-\varepsilon_i`$. For the
HOMO this estimates the first ionisation energy:
$`-\varepsilon_\mathrm{HOMO}`$ = 0.5103 Eh (13.89 eV) against the
experimental vertical value of 0.4638 Eh (12.62 eV). The estimate is too
large: the orbitals of the ion would relax and lower its energy, while
the missing electron correlation works in the opposite direction, and
the two errors cancel only in part.

The HF LUMO and the gap need more care. Virtual orbitals are not
optimised for an added electron, and with diffuse functions in the basis
the LUMO becomes a diffuse, Rydberg-like orbital whose energy is close
to zero and depends on the basis ([Table 4.3](#tbl-water-basis-choice)).
The HF gap is therefore much larger than an optical excitation energy
and is best read as a qualitative measure.

The HOMO is the out-of-plane oxygen lone pair (1b₁). The LUMO (a₁
symmetry) mixes O-H antibonding character with a large diffuse,
Rydberg-like part, so it is drawn at a lower isovalue and on a larger
box. Blue is positive, red negative:

Both orbitals are in one viewer ([Figure 4.2](#fig-water-homo-lumo); a
page holds only a few 3D viewers); the buttons show and hide them. The
default starting view of Ouroboros (a three-quarter view from the
principal axes of the molecule together with the orbital shown at the
start) puts the out-of-plane lobes of the HOMO beside the molecular
plane, so no rotation is needed:

``` r

NGLVieweR_mole(mf_w) |>
  addOrbital(mf_w, "HOMO", isolevel = 0.05, nx = 50, ny = 50, nz = 50, name = "HOMO") |>
  addOrbital(mf_w, "LUMO", isolevel = 0.02, margin = 8, nx = 50, ny = 50, nz = 50,
             name = "LUMO") |>
  addVisibilityToggle("HOMO", names = "HOMO") |>
  addVisibilityToggle("LUMO", names = "LUMO", visible = FALSE)
```

Figure 4.2: HOMO (1b₁, isovalue 0.05) and LUMO (isovalue 0.02, larger
box) of water, RHF/aug-cc-pVTZ; blue positive, red negative. The buttons
show and hide each orbital.

### 4.3 Charges and the dipole moment

Atoms coloured by their Mulliken charge (red negative, blue positive)
and labelled with it.
[`addDipole()`](https://akihav-utu.github.io/Ouroboros/reference/addDipole.md)
draws the dipole moment of the SCF result as an arrow from the centre of
mass, at 0.6 Å per Debye, in the physics convention: it points from the
negative towards the positive end of the molecule:

``` r

NGLVieweR_mole(mf_w) |>
  addAtomValues(q_mulliken, digits = 2) |>
  addDipole(mf_w)            # from the centre of mass, 0.6 Å per Debye
```

Figure 4.3: Mulliken charges of water (RHF/aug-cc-pVTZ; red negative,
blue positive) and the dipole moment drawn by
[`addDipole()`](https://akihav-utu.github.io/Ouroboros/reference/addDipole.md)
from the centre of mass, 0.6 Å per Debye, physics convention (from − to
+).

In [Figure 4.3](#fig-water-dipole) the oxygen carries the negative
charge and the hydrogens the positive, so the dipole points from O
towards the hydrogens along the HOH bisector. The HF dipole is 7 % above
experiment: HF makes bonds somewhat too ionic.

### 4.4 How much does the basis matter?

[Table 4.3](#tbl-water-basis-choice) gives the same properties in six
basis sets, with experiment in the last row. The experimental HOMO entry
is minus the first vertical ionisation energy, the quantity that
$`\varepsilon_\mathrm{HOMO}`$ approximates by Koopmans’ theorem:

``` r

choice <- do.call(rbind, lapply(
  c("6-31G*", "cc-pVDZ", "aug-cc-pVDZ", "cc-pVTZ", "aug-cc-pVTZ", "cc-pVQZ"), function(b) {
    m  <- gto_M(atom = water, basis = b, verbose = 0)
    mf <- scf_RHF(m); invisible(mf$kernel())
    t  <- mo_table(mf)
    data.frame(basis = b, functions = m$nao_nr(),
               HOMO = t$energy[t$label == "HOMO"], LUMO = t$energy[t$label == "LUMO"],
               dipole = sqrt(sum(as.vector(mf$dip_moment(unit = "Debye", verbose = 0L))^2)),
               q_O_Mulliken = atomic_charges(mf)[1],
               q_O_meta_Lowdin = atomic_charges(mf, "meta_lowdin")[1])
  }))
# Experiment: -IE (vertical, 12.62 eV) stands for the HOMO energy (Koopmans)
choice <- rbind(choice, data.frame(basis = "experiment", functions = NA, HOMO = -0.4638,
                                   LUMO = NA, dipole = 1.855, q_O_Mulliken = NA,
                                   q_O_meta_Lowdin = NA))
options(knitr.kable.NA = "—")
knitr::kable(choice, digits = c(0, 0, 4, 4, 3, 3, 3), row.names = FALSE,
             col.names = c("basis", "functions", "HOMO (Eh)", "LUMO (Eh)", "dipole (D)",
                           "q(O) Mulliken (e)", "q(O) meta-Löwdin (e)"))
```

| basis | functions | HOMO (Eh) | LUMO (Eh) | dipole (D) | q(O) Mulliken (e) | q(O) meta-Löwdin (e) |
|:---|---:|---:|---:|---:|---:|---:|
| 6-31G\* | 18 | -0.4976 | 0.2146 | 2.220 | -0.897 | -0.646 |
| cc-pVDZ | 24 | -0.4931 | 0.1855 | 2.057 | -0.306 | -0.634 |
| aug-cc-pVDZ | 41 | -0.5094 | 0.0354 | 2.000 | -0.299 | -0.678 |
| cc-pVTZ | 58 | -0.5044 | 0.1422 | 2.026 | -0.483 | -0.681 |
| aug-cc-pVTZ | 92 | -0.5103 | 0.0294 | 1.984 | -0.439 | -0.691 |
| cc-pVQZ | 115 | -0.5081 | 0.1170 | 2.008 | -0.527 | -0.690 |
| experiment | — | -0.4638 | — | 1.855 | — | — |

Table 4.3: Properties of water (RHF) in six basis sets, with experiment
in the last row. The experimental HOMO entry is minus the vertical
ionisation energy (12.62 eV); the LUMO and the charges have no
experimental counterpart (—).

- The **HOMO energy** changes by only about 0.02 Eh over the whole set.
- The **dipole moment** needs both polarisation and diffuse functions:
  aug-cc-pVDZ is already closer to the large-basis value than cc-pVTZ.
- The **LUMO** drops towards zero as soon as diffuse functions are
  added, so the HOMO-LUMO gap depends on the basis.
- **Mulliken charges** are not a physical observable. They divide the
  overlap density equally between atoms, and jump around from basis to
  basis, especially with diffuse functions. The **meta-Löwdin** charges
  (from orthogonalised atomic orbitals) are far more stable and are the
  better choice for comparisons.

**Summary of the example.** For water at RHF/aug-cc-pVTZ the HOMO is the
out-of-plane oxygen lone pair 1b₁ at -0.5103 Eh
([Figure 4.1](#fig-water-levels), [Figure 4.2](#fig-water-homo-lumo)).
By Koopmans’ theorem it overestimates the ionisation energy by 0.0465
Eh. The LUMO is a diffuse, Rydberg-like orbital, so the HOMO-LUMO gap
(0.5398 Eh) depends on the basis and is only a qualitative measure. The
dipole moment ([Figure 4.3](#fig-water-dipole)) is 7 % above experiment.
Over six basis sets ([Table 4.3](#tbl-water-basis-choice)) the HOMO
energy and the dipole converge, while the Mulliken charges do not; the
meta-Löwdin charges are the stable choice.

## 5 Water: geometry optimisation

The potential energy curve of H₂ ([Figure 2.1](#fig-h2-curve)) had one
coordinate, so its minimum could be found by a one-dimensional search.
Water has $`3N - 6 = 3`$ internal coordinates (two O-H bonds and the
angle), and larger molecules have many more. Geometry optimisers find
the minimum of $`E`$ from the energy and its gradient (the forces on the
nuclei, which PySCF computes analytically). They take quasi-Newton steps
with an approximate Hessian that is improved at every step, and work in
internal coordinates (bonds, angles, dihedrals), in which the energy
surface is closer to quadratic than in Cartesian coordinates. PySCF has
interfaces to two optimisers:

- **geomeTRIC** (`pyscf.geomopt.geometric_solver`), with
  translation-rotation internal coordinates (TRIC);
- **PyBerny** (`pyscf.geomopt.berny_solver`), an implementation of the
  Berny algorithm in redundant internal coordinates.

Both are separate Python packages (`pip install geometric pyberny`).
Ouroboros’
[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
wraps the geomeTRIC route and returns the frames for an animation with
[`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md).

The starting structure is deliberately poor: one O-H bond 1.20 Å, the
other 0.85 Å, and an angle of 150°. The method is RHF/cc-pVTZ.

``` r

# bond lengths and angle of a water molecule, Mole or trajectory frame(s)
water_geometry <- function(m) internal_coordinates(m, bonds = list(r1 = c(1, 2), r2 = c(1, 3)),
                                                   angles = list(angle = c(2, 1, 3)))
theta <- 150 * pi / 180
water_start <- sprintf("O 0 0 0; H 1.20 0 0; H %.4f %.4f 0", 0.85 * cos(theta), 0.85 * sin(theta))
water_geometry(gto_M(atom = water_start, basis = "cc-pVTZ", verbose = 0))
```

             r1          r2       angle
      1.2000000   0.8499813 149.9992722 

Both optimisers call back after each energy and gradient evaluation,
with the current molecule, energy and gradient.
[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
uses this to record every step, for either optimiser
(`solver = "geomeTRIC"` or `"berny"`); convergence thresholds are passed
on with the optimiser’s own argument names:

``` r

optimise_water <- function(solver, ...) {
  mf <- scf_RHF(gto_M(atom = water_start, basis = "cc-pVTZ", verbose = 0))
  mf$conv_tol <- 1e-11                   # tight SCF for accurate gradients
  t0  <- proc.time()[["elapsed"]]
  run <- geomopt_trajectory(mf, solver = solver, ...)
  run$seconds <- proc.time()[["elapsed"]] - t0
  run
}

runs <- list(
  "geomeTRIC, default" = optimise_water("geomeTRIC"),
  "PyBerny, default"   = optimise_water("berny"),
  "geomeTRIC, tight"   = optimise_water("geomeTRIC", convergence_energy = 1e-8,
                                        convergence_grms = 1e-5, convergence_gmax = 1.5e-5,
                                        convergence_drms = 4e-5, convergence_dmax = 6e-5),
  "PyBerny, tight"     = optimise_water("berny", gradientmax = 1.5e-5,
                                        gradientrms = 0.5e-5, stepmax = 6e-5, steprms = 4e-5))
```

The default convergence thresholds are about 4.5 × 10⁻⁴ Eh/bohr on the
largest gradient component for both optimisers; the “tight” runs lower
them about thirtyfold. The experimental equilibrium structure of water
is $`r_e`$ = 0.9572 Å and $`\theta_e`$ = 104.52° (last row of
[Table 5.1](#tbl-geomopt)):

``` r

opt_tab <- do.call(rbind, lapply(names(runs), function(k) {
  g <- water_geometry(runs[[k]]$mol)
  data.frame(optimiser = k, steps = length(runs[[k]]$energy),
             energy = tail(runs[[k]]$energy, 1),
             r1 = g[["r1"]], r2 = g[["r2"]], angle = g[["angle"]],
             seconds = runs[[k]]$seconds)
}))
opt_tab <- rbind(opt_tab, data.frame(optimiser = "experiment", steps = NA, energy = NA,
                                     r1 = 0.9572, r2 = 0.9572, angle = 104.52, seconds = NA))
show_tab <- transform(opt_tab, energy = ifelse(is.na(energy), "", sprintf("%.8f", energy)),
                      steps = ifelse(is.na(steps), "", steps),
                      seconds = ifelse(is.na(seconds), "", sprintf("%.1f", seconds)))
knitr::kable(show_tab, digits = c(0, 0, 0, 4, 4, 2, 0), row.names = FALSE, align = "lrrrrrr",
             col.names = c("optimiser, thresholds", "steps", "E (Eh)", "r(O-H1) (Å)",
                           "r(O-H2) (Å)", "angle (°)", "time (s)"))
```

| optimiser, thresholds | steps | E (Eh) | r(O-H1) (Å) | r(O-H2) (Å) | angle (°) | time (s) |
|:---|---:|---:|---:|---:|---:|---:|
| geomeTRIC, default | 8 | -76.05776969 | 0.9406 | 0.9405 | 106.00 | 2.2 |
| PyBerny, default | 8 | -76.05776968 | 0.9405 | 0.9407 | 106.01 | 2.0 |
| geomeTRIC, tight | 10 | -76.05776970 | 0.9406 | 0.9406 | 106.00 | 2.3 |
| PyBerny, tight | 9 | -76.05776970 | 0.9406 | 0.9406 | 106.00 | 2.1 |
| experiment |  |  | 0.9572 | 0.9572 | 104.52 |  |

Table 5.1: Water geometry optimisation, RHF/cc-pVTZ, from the poor
start: steps, final energy, bond lengths, angle and wall-clock time for
each optimiser and threshold set, with the experimental equilibrium
structure.

The path to the minimum, step by step (default thresholds,
[Figure 5.1](#fig-geomopt-history)).
[`plot_geomopt_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_geomopt_history.md)
draws the energy above the lowest energy reached and the norm of the
gradient, both on a log scale:

``` r

plot_geomopt_history(list(geomeTRIC = runs[["geomeTRIC, default"]],
                          PyBerny   = runs[["PyBerny, default"]]))
```

Figure 5.1: Water geometry optimisation with default thresholds
(RHF/cc-pVTZ): energy above the lowest energy reached and norm of the
nuclear gradient per step, from
[`plot_geomopt_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_geomopt_history.md).

and the geometry of each step, from the recorded frames
([Figure 5.2](#fig-geomopt-geometry)):

``` r

path <- do.call(rbind, lapply(c("geomeTRIC", "PyBerny"), function(k) {
  g <- water_geometry(runs[[paste0(k, ", default")]])          # one row per step
  rbind(data.frame(step = g$step, value = g$r1, line = paste(k, "O-H1"), panel = "r(O-H) (Å)"),
        data.frame(step = g$step, value = g$r2, line = paste(k, "O-H2"), panel = "r(O-H) (Å)"),
        data.frame(step = g$step, value = g$angle, line = paste(k, "angle"), panel = "angle (°)"))
}))
line_cols <- c("geomeTRIC O-H1" = "#2166ac", "geomeTRIC O-H2" = "#2166ac",
               "geomeTRIC angle" = "#2166ac", "PyBerny O-H1" = "#e66101",
               "PyBerny O-H2" = "#e66101", "PyBerny angle" = "#e66101")
line_types <- c("geomeTRIC O-H1" = "solid", "geomeTRIC O-H2" = "dotted", "geomeTRIC angle" = "solid",
                "PyBerny O-H1" = "solid", "PyBerny O-H2" = "dotted", "PyBerny angle" = "solid")
plot_method_comparison(path, x = "step", y = "value", colour = "line", panel = "panel",
                       colors = line_cols, linetypes = line_types, ncol = 1, point_size = 1.5,
                       reference = data.frame(value = c(0.9572, 104.52),
                                              panel = c("r(O-H) (Å)", "angle (°)"),
                                              label = c("experiment", "experiment")),
                       xlab = "optimisation step", ylab = NULL)
```

Figure 5.2: Bond lengths (solid O-H1, dotted O-H2) and H-O-H angle per
optimisation step, default thresholds; dashed lines: experimental
equilibrium values.

Both optimisers reach the same minimum from the poor start in a handful
of steps: the bonds become equal and the angle closes from 150°. With
tight thresholds they agree to 3e-06 Å in the bond length and 0.0005° in
the angle; the default results differ slightly more, within their
thresholds.

Compared with experiment, the RHF/cc-pVTZ bond is 0.017 Å too short and
the angle 1.5° too wide. This is the usual HF pattern, also seen for H₂
(Section [2](#sec-h2-curve)). In a correlated wave function the
electrons partly occupy antibonding orbitals, which weakens and
lengthens the bonds; HF lacks this, so its bonds come out too short and
too stiff. Correlated methods such as MP2 or CCSD(T) bring both values
close to experiment.

**Summary of the example.** From a deliberately poor start, geomeTRIC
and PyBerny reach the same RHF/cc-pVTZ minimum of water in 8 and 8 steps
with default thresholds ([Table 5.1](#tbl-geomopt),
[Figure 5.1](#fig-geomopt-history),
[Figure 5.2](#fig-geomopt-geometry)). With tight thresholds the two
results agree closely. Against experiment the O-H bond is 0.017 Å too
short and the angle 1.5° too wide, the typical HF pattern of too short,
too stiff bonds.

## 6 Roothaan-Hall equations by hand

### 6.1 What the Roothaan-Hall equations are

In Hartree-Fock theory each electron moves in the average field of all
the others. The orbitals $`\phi_i`$ are the solutions of the HF
equations

``` math
\hat f\,\phi_i = \varepsilon_i\,\phi_i ,
```

where the Fock operator $`\hat f`$ contains the kinetic energy, the
attraction to the nuclei, and the Coulomb and exchange interaction with
the other electrons. Since $`\hat f`$ is built from the occupied
orbitals themselves, these are coupled integro-differential equations
for functions in three-dimensional space, and they cannot be solved
directly for a molecule.

C. C. J. Roothaan and G. G. Hall (independently, 1951) turned them into
matrix equations. Each molecular orbital is written as a linear
combination of $`n`$ fixed basis functions $`\chi_\mu`$ (the LCAO
expansion), $`\phi_i = \sum_\mu C_{\mu i}\,\chi_\mu`$. Inserting this
into the HF equations and projecting onto each basis function gives the
**Roothaan-Hall equations**

``` math
\mathbf{F}\,\mathbf{C} = \mathbf{S}\,\mathbf{C}\,\boldsymbol{\varepsilon} ,
```

an $`n \times n`$ matrix problem in which

- $`\mathbf{C}`$ holds the orbital coefficients; column $`i`$ is orbital
  $`\phi_i`$ (the `mo_coeff` of PySCF),
- $`\boldsymbol{\varepsilon}`$ is the diagonal matrix of orbital
  energies (`mo_energy`),
- $`\mathbf{S}`$ is the overlap matrix,
  $`S_{\mu\nu} = \langle\chi_\mu|\chi_\nu\rangle`$. Atomic basis
  functions on different atoms overlap, so $`\mathbf{S}`$ is not the
  unit matrix, which makes this a *generalised* eigenvalue problem,
- $`\mathbf{F}`$ is the Fock matrix,
  $`F_{\mu\nu} = \langle\chi_\mu|\hat f|\chi_\nu\rangle`$. For a
  closed-shell molecule

``` math
F_{\mu\nu} = h_{\mu\nu} + \sum_{\lambda\sigma} D_{\lambda\sigma}
\left[(\mu\nu|\lambda\sigma) - \tfrac12(\mu\lambda|\nu\sigma)\right],
\qquad
D_{\lambda\sigma} = 2\sum_{i}^{\mathrm{occ}} C_{\lambda i} C_{\sigma i},
```

with $`h_{\mu\nu}`$ the one-electron (kinetic + nuclear attraction)
integrals, $`(\mu\nu|\lambda\sigma)`$ the two-electron repulsion
integrals, and $`\mathbf{D}`$ the density matrix of the occupied
orbitals. The first term in brackets is the Coulomb repulsion, the
second the exchange.

The total energy is
$`E = \tfrac12 \sum_{\mu\nu} D_{\mu\nu}(h_{\mu\nu} + F_{\mu\nu}) + E_\mathrm{nuc}`$.

The catch is that $`\mathbf{F}`$ depends on $`\mathbf{D}`$, i.e. on the
solution $`\mathbf{C}`$. The equations are therefore solved by
iteration, the **self-consistent field (SCF)** procedure:

1.  compute the integrals $`\mathbf{S}`$, $`\mathbf{h}`$ and
    $`(\mu\nu|\lambda\sigma)`$ once;
2.  guess a density matrix $`\mathbf{D}`$;
3.  build $`\mathbf{F}(\mathbf{D})`$;
4.  solve
    $`\mathbf{F}\mathbf{C} = \mathbf{S}\mathbf{C}\boldsymbol{\varepsilon}`$
    for $`\mathbf{C}`$ and $`\boldsymbol{\varepsilon}`$;
5.  form a new $`\mathbf{D}`$ from the occupied columns of
    $`\mathbf{C}`$;
6.  repeat from step 3 until $`\mathbf{D}`$ and $`E`$ no longer change.

Every [`kernel()`](https://rdrr.io/r/stats/kernel.html) call in the
examples above runs exactly this loop. In the first example (Section
[1](#sec-h2-first)) the problem was only $`2 \times 2`$: the two columns
of `mo_coeff` and the two `mo_energy` values solve it. A quick check
that they do, with the Fock matrix PySCF built at convergence:

``` r

F_h2 <- mf_h2$get_fock()
S_h2 <- mol_h2$intor("int1e_ovlp")
C_h2 <- mf_h2$mo_coeff
max(abs(F_h2 %*% C_h2 - S_h2 %*% C_h2 %*% diag(as.vector(mf_h2$mo_energy))))   # F C - S C eps
```

    [1] 1.665335e-16

### 6.2 The SCF loop written out in R

Here the whole procedure is written in R, for water in the minimal
STO-3G basis ($`n = 7`$ basis functions, 5 doubly occupied orbitals).
PySCF only supplies the integrals (step 1):

``` r

mol <- gto_M(atom = water, basis = "sto-3g", verbose = 0)
n    <- mol$nao_nr()
nocc <- mol$nelectron %/% 2
S    <- mol$intor("int1e_ovlp")                        # overlap matrix S
h    <- mol$intor("int1e_kin") + mol$intor("int1e_nuc")  # one-electron matrix h
eri  <- mol$intor("int2e")                # n x n x n x n array, (mu nu|lambda sigma)
Enuc <- mol$energy_nuc()
c(n = n, nocc = nocc, E_nuc = Enuc)
```

           n     nocc    E_nuc
    7.000000 5.000000 9.189534 

Step 3, the Fock matrix. Reshaping the 4-index array to an
$`n^2 \times n^2`$ matrix turns the Coulomb and exchange sums into
matrix-vector products:

``` r

Jmat <- matrix(eri, n^2, n^2)                        # rows (mu,nu), columns (lambda,sigma)
Kmat <- matrix(aperm(eri, c(1, 3, 2, 4)), n^2, n^2)  # (mu lambda|nu sigma)
fock <- function(D) h + matrix(Jmat %*% c(D), n) - 0.5 * matrix(Kmat %*% c(D), n)
```

Step 4, the Roothaan-Hall equations. With the symmetric
orthogonalisation $`\mathbf{X} = \mathbf{S}^{-1/2}`$ and
$`\mathbf{C} = \mathbf{X}\mathbf{C}'`$, the generalised problem becomes
an ordinary symmetric eigenvalue problem
$`\mathbf{F}'\mathbf{C}' = \mathbf{C}'\boldsymbol{\varepsilon}`$ with
$`\mathbf{F}' = \mathbf{X}\mathbf{F}\mathbf{X}`$, which
[`eigen()`](https://rdrr.io/r/base/eigen.html) solves. Step 5 forms the
new density matrix from the `nocc` lowest orbitals:

``` r

es <- eigen(S, symmetric = TRUE)
X  <- es$vectors %*% diag(1 / sqrt(es$values)) %*% t(es$vectors)   # S^(-1/2)

solve_roothaan_hall <- function(F) {
  e <- eigen(X %*% F %*% X, symmetric = TRUE)   # F' C' = C' eps
  o <- order(e$values)                           # lowest orbital first
  C <- X %*% e$vectors[, o]                      # back to the AO basis: C = X C'
  list(eps = e$values[o], C = C,
       D = 2 * C[, 1:nocc, drop = FALSE] %*% t(C[, 1:nocc, drop = FALSE]))  # step 5
}
```

Steps 2 and 6, the loop. The initial guess solves the Roothaan-Hall
equations with $`\mathbf{F} = \mathbf{h}`$, i.e. for electrons that do
not see each other (the core-Hamiltonian guess); the loop stops when the
energy and the density no longer change:

``` r

s <- solve_roothaan_hall(h)        # step 2: core-Hamiltonian guess
history <- data.frame()
for (cycle in 1:100) {
  F   <- fock(s$D)                                  # step 3
  E   <- 0.5 * sum(s$D * (h + F)) + Enuc
  new <- solve_roothaan_hall(F)                     # steps 4 and 5
  dD  <- sqrt(mean((new$D - s$D)^2))
  history <- rbind(history, data.frame(cycle = cycle, energy = E, rms_dD = dD))
  s <- new
  if (cycle > 1 && abs(diff(tail(history$energy, 2))) < 1e-10 && dD < 1e-8) break  # step 6
}
E_hand <- tail(history$energy, 1)
cat(sprintf("hand-written SCF: E = %.10f Eh after %d cycles\n", E_hand, cycle))
```

    hand-written SCF: E = -74.9630231385 Eh after 20 cycles

At convergence the orbitals solve the Roothaan-Hall equations with the
Fock matrix built from their own density, which is what
*self-consistent* means:

``` r

F_conv <- fock(s$D)
max(abs(F_conv %*% s$C - S %*% s$C %*% diag(s$eps)))   # F C - S C eps
```

    [1] 3.056109e-09

The same calculation with PySCF’s own RHF, which uses a better initial
guess and DIIS extrapolation and so needs fewer cycles
([Table 6.1](#tbl-rh-pyscf-check)):

``` r

mf_sto <- scf_RHF(mol)
E_pyscf <- mf_sto$kernel()
knitr::kable(data.frame(
  quantity = c("total energy, hand-written (Eh)", "total energy, PySCF (Eh)",
               "max |orbital energy difference| (Eh)"),
  value    = c(sprintf("%.10f", E_hand), sprintf("%.10f", E_pyscf),
               sprintf("%.1e", max(abs(s$eps - as.vector(mf_sto$mo_energy)))))),
  col.names = c("quantity", "value"), align = c("l", "r"))
```

| quantity                               |          value |
|:---------------------------------------|---------------:|
| total energy, hand-written (Eh)        | -74.9630231385 |
| total energy, PySCF (Eh)               | -74.9630231385 |
| max \|orbital energy difference\| (Eh) |        9.4e-07 |

Table 6.1: Hand-written SCF against PySCF’s RHF for water (STO-3G).

The energy error falls roughly geometrically with each cycle
([Figure 6.1](#fig-scf-convergence)), the signature of plain fixed-point
iteration (the hover text gives the values):

``` r

history$error <- history$energy - E_pyscf
plot_ly(history, x = ~cycle, y = ~pmax(abs(error), 1e-14), type = "scatter",
        mode = "lines+markers", name = "|E - E_converged|",
        text = ~sprintf("cycle %d<br>E = %.10f Eh<br>rms dD = %.1e", cycle, energy, rms_dD),
        hoverinfo = "text") |>
  add_trace(y = ~rms_dD, name = "rms density change", text = NULL, hoverinfo = "y") |>
  layout(yaxis = list(type = "log", title = "Eh  /  density units", exponentformat = "e"),
         xaxis = list(title = "SCF cycle"), legend = list(x = 0.6, y = 0.95))
```

Figure 6.1: Convergence of the hand-written SCF for water (STO-3G):
energy error relative to the converged PySCF energy and rms change of
the density matrix per cycle.

**Summary of the example.** The Roothaan-Hall equations
$`\mathbf{F}\mathbf{C} = \mathbf{S}\mathbf{C}\boldsymbol{\varepsilon}`$
turn the HF equations into a matrix problem, solved by iteration because
$`\mathbf{F}`$ depends on its own solution. Written out in R with only
the integrals from PySCF, the SCF loop converges for water/STO-3G in 20
cycles to the PySCF energy within 1e-12 Eh
([Table 6.1](#tbl-rh-pyscf-check)). The error falls geometrically, as
plain fixed-point iteration does ([Figure 6.1](#fig-scf-convergence)).

## 7 Electron spin: unrestricted HF

### 7.1 Alpha and beta electrons

An electron has spin $`\tfrac12`$, with two possible orientations, *up*
($`\alpha`$, $`m_s = +\tfrac12`$) and *down* ($`\beta`$,
$`m_s = -\tfrac12`$). In HF each electron occupies a *spin orbital*, a
spatial orbital times $`\alpha`$ or $`\beta`$.

- **Closed shell.** All electrons are paired, $`N_\alpha = N_\beta`$.
  RHF uses the same spatial orbital for each $`\alpha\beta`$ pair, as in
  all examples so far.
- **Open shell.** Radicals, triplet states and most transition-metal
  complexes have unpaired electrons, $`N_\alpha \neq N_\beta`$. The
  total spin is $`S = (N_\alpha - N_\beta)/2`$ and the multiplicity is
  $`2S + 1`$: doublet, triplet, and so on. In PySCF `gto_M(spin = ...)`
  sets $`N_\alpha - N_\beta = 2S`$.
- **UHF**, unrestricted HF, gives the $`\alpha`$ and $`\beta`$ electrons
  separate spatial orbitals. An $`\alpha`$ electron feels exchange only
  with the other $`\alpha`$ electrons, so the two sets of orbitals
  differ. The Roothaan-Hall equations of Section [6](#sec-roothaan-hall)
  become two coupled sets, the Pople-Nesbet equations
  $`\mathbf{F}^\alpha\mathbf{C}^\alpha = \mathbf{S}\mathbf{C}^\alpha\boldsymbol{\varepsilon}^\alpha`$
  and
  $`\mathbf{F}^\beta\mathbf{C}^\beta = \mathbf{S}\mathbf{C}^\beta\boldsymbol{\varepsilon}^\beta`$,
  which share the Coulomb term of the total density.
- **ROHF**, restricted open-shell HF, keeps doubly occupied orbitals
  identical for $`\alpha`$ and $`\beta`$ and adds singly occupied ones.

### 7.2 An open-shell molecule: O₂

Oxygen is the classic case. Its ground state is a triplet: two unpaired
electrons with parallel spin in the two degenerate antibonding
$`\pi_g^*`$ orbitals. This makes liquid oxygen paramagnetic. With 16
electrons and $`2S = 2`$ there are 9 $`\alpha`$ and 7 $`\beta`$
electrons (experimental bond length 1.2075 Å, cc-pVTZ basis):

``` r

o2 <- gto_M(atom = "O 0 0 0; O 0 0 1.2075", basis = "cc-pVTZ",
            spin = 2, symmetry = TRUE, verbose = 0)
unlist(o2$nelec)                       # N_alpha, N_beta
```

    [1] 9 7

``` r

mf_o2 <- scf$UHF(o2)
E_o2  <- mf_o2$kernel()
cat(sprintf("E(UHF) = %.6f Eh, converged: %s\n", E_o2, mf_o2$converged))
```

    E(UHF) = -149.675169 Eh, converged: TRUE

Unrestricted results hold two of everything. In R, `mo_energy`,
`mo_coeff` and `mo_occ` are lists or arrays with an $`\alpha`$ and a
$`\beta`$ part, and
[`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md)
returns one row per orbital and spin. For an unrestricted result
[`plot_mo_diagram()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_diagram.md)
draws the $`\alpha`$ and $`\beta`$ levels in two columns
([Figure 7.1](#fig-o2-uhf-levels)), labelled with the symmetry of each
orbital ($`\sigma`$/$`\pi`$, gerade/ungerade) from PySCF’s point-group
tools. The O 1s core orbitals near −20.7 Eh are left out:

``` r

plot_mo_diagram(mf_o2, unit = "Hartree")
```

Figure 7.1: UHF orbital levels of triplet O₂ (cc-pVTZ, 1.2075 Å), α and
β electrons in separate columns; the O 1s core levels are left out.

The two extra $`\alpha`$ electrons fill both $`\pi_g^*`$ orbitals, which
are empty for $`\beta`$. The $`\alpha`$ and $`\beta`$ levels of the same
orbital also differ in energy. An $`\alpha`$ electron has exchange with
more same-spin partners and is held more tightly, so the occupied
$`\alpha`$ levels lie below their $`\beta`$ counterparts.

The **spin density** $`\rho_\alpha - \rho_\beta`$
([Figure 7.2](#fig-o2-spin-density)) shows where the unpaired electrons
are. Here it has the shape of the two $`\pi_g^*`$ orbitals together: a
ring around the O-O axis at each atom, with a nodal plane at the bond
centre. Blue marks an excess of $`\alpha`$ spin and red an excess of
$`\beta`$, which spin polarisation produces only in small regions. The
Mulliken spin populations give the same picture in numbers, one unpaired
electron on each oxygen:

``` r

spin_populations(mf_o2)
```

    O O
    1 1 

``` r

NGLVieweR_mole(mf_o2) |>
  addDensity(mf_o2, type = "spin", isolevel = 0.01, nx = 50, ny = 50, nz = 50)
```

Figure 7.2: Spin density ρ_(α) − ρ_(β) of triplet O₂ (UHF/cc-pVTZ),
isovalue 0.01; blue: excess α spin, red: excess β spin.

UHF has more freedom than ROHF, so its energy is lower
([Table 7.1](#tbl-o2-rohf)):

``` r

mf_o2_ro <- scf$ROHF(o2)
E_o2_ro  <- mf_o2_ro$kernel()
knitr::kable(data.frame(
  method = c("UHF", "ROHF"), energy = sprintf("%.6f", c(E_o2, E_o2_ro)),
  S2 = sprintf("%.4f", c(unlist(mf_o2$spin_square())[1], unlist(mf_o2_ro$spin_square())[1]))),
  col.names = c("method", "E (Eh)", "⟨S²⟩"), align = "lrr")
```

| method |      E (Eh) |   ⟨S²⟩ |
|:-------|------------:|-------:|
| UHF    | -149.675169 | 2.0426 |
| ROHF   | -149.652579 | 2.0000 |

Table 7.1: O₂ triplet (cc-pVTZ, 1.2075 Å): UHF and ROHF energies and
⟨S²⟩ (exact value 2).

ROHF has a single set of orbitals, doubly, singly or not occupied, so it
gives the classical textbook diagram of O₂
([Figure 7.3](#fig-o2-rohf-diagram)): the valence orbitals of two O
atoms on the sides, the molecular orbitals in the middle, and the two
unpaired electrons in the degenerate $`\pi_g^*`$ pair (Hund’s rule). The
side levels are those of spherical O atoms in the same basis:

``` r

plot_mo_diagram(mf_o2_ro, fragments = list(O = 1, O = 2), unit = "Hartree", annotate = TRUE)
```

Figure 7.3: Textbook molecular orbital diagram of O₂ from ROHF/cc-pVTZ,
with the valence levels of two spherical O atoms on the sides; the two
unpaired electrons are in the degenerate π_(g) pair.

### 7.3 Spin contamination

The exact wave function is an eigenfunction of the total spin, with
$`\langle S^2\rangle = S(S+1)`$: 0 for a singlet, 0.75 for a doublet, 2
for a triplet. A UHF determinant generally is not, because its
$`\alpha`$ and $`\beta`$ orbitals differ, and it mixes in some higher
spin states. This is *spin contamination*. For a single determinant

``` math
\langle S^2\rangle_\mathrm{UHF} = S(S+1) + N_\beta
  - \sum_{i}^{N_\alpha}\sum_{j}^{N_\beta} \left|\langle\phi_i^\alpha|\phi_j^\beta\rangle\right|^2 ,
```

so the excess comes from $`\beta`$ orbitals that do not match any
$`\alpha`$ orbital. ROHF orbitals match by construction and give exactly
$`S(S+1)`$. The formula computed directly from the orbital coefficients,
against PySCF’s `spin_square()`:

``` r

spin_part <- function(x, s) if (is.list(x)) x[[s]] else if (length(dim(x)) == 3) x[s, , ] else x[s, ]
S_o2 <- o2$intor("int1e_ovlp")
C_a <- spin_part(mf_o2$mo_coeff, 1)[, spin_part(mf_o2$mo_occ, 1) > 0]   # occupied alpha
C_b <- spin_part(mf_o2$mo_coeff, 2)[, spin_part(mf_o2$mo_occ, 2) > 0]   # occupied beta
S_spin <- (ncol(C_a) - ncol(C_b)) / 2
overlap_ab <- t(C_a) %*% S_o2 %*% C_b                                  # <phi_i^a | phi_j^b>
c(exact = S_spin * (S_spin + 1),
  UHF_by_hand = S_spin * (S_spin + 1) + ncol(C_b) - sum(overlap_ab^2),
  UHF_pyscf = unlist(mf_o2$spin_square())[1])
```

          exact UHF_by_hand   UHF_pyscf
       2.000000    2.042608    2.042608 

For O₂ the contamination is small, about 2 %. A rule of thumb is to
trust a UHF result when $`\langle S^2\rangle`$ deviates from $`S(S+1)`$
by no more than about 10 %. Much larger contamination arises when UHF
breaks the spin symmetry on purpose, as in the next example.

### 7.4 When UHF breaks the spin symmetry: H₂ dissociation

Restricted HF puts both electrons of H₂ into the same spatial orbital
$`\sigma_g`$. At large distance this wave function is still half ionic
(H⁺H⁻ + H⁻H⁺), and its energy stays far above two hydrogen atoms, as
already seen in the potential energy curve
([Figure 2.1](#fig-h2-curve)). UHF can do better by placing the
$`\alpha`$ electron on one atom and the $`\beta`$ electron on the other.
It needs a nudge to get there, though: started from the RHF orbitals it
stays restricted, since that is a stationary point too. Here the guess
mixes the $`\alpha`$ and $`\beta`$ HOMOs with the LUMO in opposite
directions. Full configuration interaction (FCI), which is exact in the
basis, is the reference ([Table 7.2](#tbl-h2-scan),
[Figure 7.4](#fig-h2-dissociation)).

``` r

h2_point <- function(R, basis = "cc-pVDZ") {
  m <- gto_M(atom = sprintf("H 0 0 0; H 0 0 %.4f", R), basis = basis, verbose = 0)
  r <- scf_RHF(m); e_rhf <- r$kernel()
  # broken-symmetry guess: alpha HOMO + LUMO, beta HOMO - LUMO
  C <- r$mo_coeff
  ca <- (C[, 1] + C[, 2]) / sqrt(2); cb <- (C[, 1] - C[, 2]) / sqrt(2)
  dm0 <- aperm(array(c(outer(ca, ca), outer(cb, cb)), c(nrow(C), nrow(C), 2)), c(3, 1, 2))
  u <- scf$UHF(m); e_uhf <- u$kernel(dm0 = dm0)
  e_fci <- fci$FCI(r)$kernel()[[1]]
  list(row = data.frame(R = R, RHF = e_rhf, UHF = e_uhf, FCI = e_fci,
                        S2 = unlist(u$spin_square())[1]),
       uhf = u)
}
R_grid <- c(seq(0.5, 1.2, by = 0.05), seq(1.3, 4.0, by = 0.1))
scan <- do.call(rbind, lapply(R_grid, function(R) h2_point(R)$row))
E_H <- scf$UHF(gto_M(atom = "H 0 0 0", basis = "cc-pVDZ", spin = 1, verbose = 0))$kernel()  # one H atom
```

``` r

knitr::kable(scan[scan$R %in% c(0.75, 1.5, 2.5, 4.0), ], digits = 5, row.names = FALSE,
             col.names = c("R (Å)", "E(RHF) (Eh)", "E(UHF) (Eh)", "E(FCI) (Eh)", "⟨S²⟩ (UHF)"))
```

| R (Å) | E(RHF) (Eh) | E(UHF) (Eh) | E(FCI) (Eh) | ⟨S²⟩ (UHF) |
|------:|------------:|------------:|------------:|-----------:|
|  0.75 |    -1.12874 |    -1.12874 |    -1.16359 |    0.00000 |
|  1.50 |    -1.00219 |    -1.02138 |    -1.06153 |    0.58251 |
|  2.50 |    -0.86533 |    -0.99936 |    -1.00313 |    0.97770 |
|  4.00 |    -0.78220 |    -0.99857 |    -0.99861 |    0.99976 |

Table 7.2: H₂ (cc-pVDZ) at four distances: RHF, UHF and FCI energies
(Eh) and the UHF ⟨S²⟩.

``` r

diss <- rbind(
  data.frame(R = scan$R, value = scan$RHF, method = "RHF", panel = "E (Eh)"),
  data.frame(R = scan$R, value = scan$UHF, method = "UHF", panel = "E (Eh)"),
  data.frame(R = scan$R, value = scan$FCI, method = "FCI (exact in basis)", panel = "E (Eh)"),
  data.frame(R = scan$R, value = scan$S2, method = "UHF", panel = "UHF <S²>"))
plot_method_comparison(diss, x = "R", y = "value", colour = "method", panel = "panel",
                       colors = c("RHF" = "#b2182b", "UHF" = "#2166ac",
                                  "FCI (exact in basis)" = "black"),
                       reference = data.frame(value = 2 * E_H, label = "2 E(H)", panel = "E (Eh)",
                                              linetype = "dotted"),
                       ncol = 1, point_size = 1, xlab = "H-H distance (Å)", ylab = NULL)
```

Figure 7.4: Dissociation of H₂ (cc-pVDZ). Top: RHF, UHF (broken-symmetry
guess) and FCI energies, with the energy of two H atoms (dotted).
Bottom: ⟨S²⟩ of the UHF solution.

In [Figure 7.4](#fig-h2-dissociation) the UHF curve leaves the RHF curve
at the Coulson-Fischer point, which on this grid lies between 1.2 and
1.3 Å, and from there $`\langle S^2\rangle`$ rises towards 1: an equal
mixture of singlet and triplet. At 2.5 Å the two spin orbitals have
separated ([Figure 7.5](#fig-h2-uhf-orbitals)), $`\alpha`$ (blue/cyan)
on one atom and $`\beta`$ (orange) on the other:

``` r

uhf_25 <- h2_point(2.5)$uhf
NGLVieweR_mole(uhf_25) |>
  addOrbital(uhf_25, "HOMO", spin = "alpha", color = c("#2166ac", "#67a9cf"),
             isolevel = 0.04, name = "alpha HOMO", nx = 40, ny = 40, nz = 40) |>
  addOrbital(uhf_25, "HOMO", spin = "beta", color = c("#e66101", "#fdb863"),
             isolevel = 0.04, name = "beta HOMO", nx = 40, ny = 40, nz = 40)
```

Figure 7.5: UHF orbitals of H₂ at 2.5 Å (cc-pVDZ): the α HOMO
(blue/cyan) on one atom and the β HOMO (orange) on the other.

**Summary of the example.** UHF gives $`\alpha`$ and $`\beta`$ electrons
separate orbitals. For triplet O₂ the two unpaired $`\alpha`$ electrons
sit in $`\pi_g^*`$ ([Figure 7.1](#fig-o2-uhf-levels),
[Figure 7.2](#fig-o2-spin-density)). The UHF energy is 22.6 mEh below
ROHF, at the cost of a small spin contamination, ⟨S²⟩ = 2.0426 instead
of 2 ([Table 7.1](#tbl-o2-rohf)). ROHF gives the textbook MO diagram
([Figure 7.3](#fig-o2-rohf-diagram)). For stretched H₂, UHF breaks the
spin symmetry beyond the Coulson-Fischer point and dissociates correctly
to two H atoms, where RHF does not, but ⟨S²⟩ rises towards 1
([Table 7.2](#tbl-h2-scan), [Figure 7.4](#fig-h2-dissociation),
[Figure 7.5](#fig-h2-uhf-orbitals)).

## Session information

``` r

cat(sprintf("PySCF %s, R %s, Ouroboros %s, RPySCF %s\n",
            pyscf_version(), getRversion(),
            packageVersion("Ouroboros"), packageVersion("RPySCF")))
```

    PySCF 2.15.0, R 4.5.3, Ouroboros 0.1.0, RPySCF 0.0.1
