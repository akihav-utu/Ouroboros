# Electron correlation beyond Hartree-Fock: MP2, CI and coupled cluster

Hartree-Fock (HF) treats each electron in the average field of the
others (see the companion page of simple HF examples). The energy it
misses is the **correlation energy**: electrons avoid each other more
than an average field allows. This page shows the methods that recover
it, from perturbation theory to coupled cluster and full configuration
interaction, again with small molecules so that each calculation takes
seconds.

1.  [Helium atom and LiF](#sec-he-lif): HF, MP2, CISD, CCSD and FCI. Why
    do CISD, CCSD and FCI agree for helium but not for LiF?
2.  [H₂ dissociation](#sec-h2-dissociation): RHF, UHF, MP2, CCSD and FCI
    from short distances to separated atoms. Why RMP2 breaks down while
    CCSD stays exact.
3.  [Water: accuracy of the total energy against computational
    cost](#sec-water-cost): HF, MP2, CISD, CCSD, CCSD(T) and FCI from
    STO-3G to cc-pVQZ; energies, correlation energies and timings, and
    the complete-basis-set limit.
4.  [Helium dimer: London dispersion](#sec-he2-dispersion): a bond that
    HF cannot describe at all; interaction energy curves and the
    counterpoise correction for the basis-set superposition error.
5.  [Ionisation energies](#sec-ionisation): Koopmans’ theorem, ΔSCF,
    ΔMP2, ΔCCSD(T) and EOM-IP-CCSD for Ne, H₂O and NH₃; orbital
    relaxation and electron correlation, and why Koopmans works as well
    as it does.
6.  [Natural orbitals and multireference
    character](#sec-lih-natural-orbitals): LiH from the ionic bond to
    neutral atoms with HF, CASSCF and FCI; when one determinant is no
    longer enough.
7.  [Excited states of formaldehyde](#sec-formaldehyde): CIS, TDHF and
    EOM-CCSD; the dark n→π\* state, bright π→π\* and Rydberg states, the
    effect of diffuse functions, and the TDHF triplet problem.

The 3D views are NGLVieweR widgets: drag to rotate, scroll to zoom,
right drag to rotate in the screen plane, and press `r` (after a click
on the viewer) to reset the view. The graphs are plotly: hover for
values, drag to zoom, double-click to reset. R code is shown in
blue-edged blocks, its printed output in yellow-edged blocks, and the
narrative as plain text.

Units: energies are in Hartree (Eh, the atomic unit that PySCF returns;
1 Eh = 1000 mEh = 27.2114 eV = 627.51 kcal/mol), with eV given in
parentheses only where a value is compared with an experimental number
quoted in eV. Distances are in Ångström (Å).

``` r

library(RPySCF)      # PySCF from R
library(Ouroboros)   # viewers and helpers
library(plotly)

lib <- pyscf_import("lib")
fci   <- pyscf_import("fci")
ao2mo <- pyscf_import("ao2mo")

options(Ouroboros.interactive = TRUE)

# Water near its experimental geometry (Å), as on the HF page
water <- "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692"

# Colours used for the methods on this page
method_cols <- c(HF = "#7f7f7f", MP2 = "#e6ab02", CISD = "#d95f02",
                 CCSD = "#1b9e77", "CCSD(T)" = "#7570b3", FCI = "#2166ac")
```

## 1 Helium atom and LiF: when are CISD, CCSD and FCI the same?

### 1.1 Correlation energy and the methods

Within a given basis set the best possible wavefunction is the **full
configuration interaction** (FCI) wavefunction: a linear combination of
*all* Slater determinants that can be made by distributing the electrons
over the orbitals. Starting from the HF determinant $`\Phi_0`$, the
other determinants are classified by how many electrons are moved from
occupied orbitals ($`i, j, k, \dots`$) to virtual orbitals
($`a, b, c, \dots`$):

``` math
\Psi_\text{FCI} = c_0 \Phi_0
 + \sum_{ia} c_i^a \Phi_i^a
 + \sum_{ijab} c_{ij}^{ab} \Phi_{ij}^{ab}
 + \sum_{ijkabc} c_{ijk}^{abc} \Phi_{ijk}^{abc} + \dots
```

with singles, doubles, triples, quadruples and so on up to as many
excitations as there are electrons. The correlation energy *in this
basis* is $`E_\text{corr} = E_\text{FCI} - E_\text{HF}`$. FCI grows
factorially with the size of the system, so practical methods
approximate it:

- **MP2** (second-order Møller-Plesset perturbation theory) treats the
  difference between the true Hamiltonian and the Fock operator as a
  perturbation. For a closed shell in spatial orbitals,
  ``` math
  E^{(2)} = \sum_{ij}^\text{occ}\sum_{ab}^\text{vir}
    \frac{(ia|jb)\,\left[2(ia|jb) - (ib|ja)\right]}
         {\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b},
  ```
  where $`(ia|jb)`$ are two-electron integrals over molecular orbitals
  and $`\varepsilon`$ the HF orbital energies. It is not variational:
  the energy can lie below FCI.
- **CISD** (configuration interaction with singles and doubles) keeps
  only the first three terms of the expansion above and finds the
  coefficients variationally (lowest energy).
- **CCSD** (coupled cluster with singles and doubles) writes the
  wavefunction as an exponential,
  $`\Psi_\text{CCSD} = e^{T_1 + T_2}\Phi_0`$, where $`T_1`$ and $`T_2`$
  create single and double excitations with amplitudes $`t_i^a`$ and
  $`t_{ij}^{ab}`$. Expanding the exponential,
  ``` math
  e^{T}\Phi_0 = \left(1 + T_1 + T_2 + \tfrac{1}{2}T_1^2 + T_1 T_2
                 + \tfrac{1}{2}T_2^2 + \dots\right)\Phi_0 ,
  ```
  shows that CCSD also contains triple and quadruple excitations, but
  only as *products* of lower ones: $`\tfrac{1}{2}T_2^2`$ describes two
  independent pair excitations happening at the same time.
- **CCSD(T)** adds the effect of connected triple excitations by
  perturbation theory; it is the usual “gold standard” for molecules
  near their equilibrium geometry.

`run_methods()` below runs them all from one converged HF result.
`frozen` keeps the given number of lowest orbitals doubly occupied in
every correlated method (the *frozen-core* approximation: core electrons
are hardly affected by bonding, and most basis sets cannot describe
their correlation anyway).

``` r

run_methods <- function(mf, frozen = NULL, triples = TRUE, fci = TRUE) {
  frz <- if (is.null(frozen)) NULL else as.integer(frozen)
  e <- c(HF = mf$e_tot)
  mymp <- mp_MP2(mf, frozen = frz);  mymp$kernel();  e["MP2"]  <- mymp$e_tot
  myci <- ci_CISD(mf, frozen = frz); myci$kernel(); e["CISD"] <- myci$e_tot
  mycc <- cc_CCSD(mf, frozen = frz); mycc$kernel(); e["CCSD"] <- mycc$e_tot
  if (triples) e["CCSD(T)"] <- mycc$e_tot + mycc$ccsd_t()
  if (fci) {
    # FCI in the space of the non-frozen orbitals: a CASCI over all of them
    nfrz  <- if (is.null(frz)) 0L else frz
    norb  <- as.integer(mf$mol$nao - nfrz)
    nelec <- as.integer(mf$mol$nelectron - 2 * nfrz)
    mycas <- mcscf_CASCI(mf, norb, nelec)
    mycas$verbose <- 0L
    mycas$kernel()
    e["FCI"] <- mycas$e_tot
    attr(e, "casci") <- mycas
  }
  attr(e, "ccsd") <- mycc
  e
}

# Table of total energies, correlation energies and the error against FCI
method_table <- function(e) {
  e <- c(e)                                  # drop the attached method objects
  e_corr_fci <- e[["FCI"]] - e[["HF"]]
  data.frame(method       = names(e),
             energy_Eh    = unname(e),
             E_corr_Eh    = unname(e - e[["HF"]]),
             error_mEh    = unname(1000 * (e - e[["FCI"]])),
             recovered_pc = unname(100 * (e - e[["HF"]]) / e_corr_fci))
}
```

### 1.2 Helium: two electrons

The helium atom in the cc-pVTZ basis (14 basis functions):

``` r

mol_he <- gto_M(atom = "He 0 0 0", basis = "cc-pvtz", verbose = 0)
mf_he  <- scf_RHF(mol_he)
invisible(mf_he$kernel())
e_he <- run_methods(mf_he)
knitr::kable(method_table(e_he), digits = c(0, 7, 7, 4, 2), format.args = list(digits = 12))
```

| method  |  energy_Eh |  E_corr_Eh | error_mEh | recovered_pc |
|:--------|-----------:|-----------:|----------:|-------------:|
| HF      | -2.8611533 |  0.0000000 |   39.0788 |          0.0 |
| MP2     | -2.8942909 | -0.0331376 |    5.9413 |         84.8 |
| CISD    | -2.9002322 | -0.0390788 |    0.0000 |        100.0 |
| CCSD    | -2.9002322 | -0.0390788 |    0.0000 |        100.0 |
| CCSD(T) | -2.9002322 | -0.0390788 |    0.0000 |        100.0 |
| FCI     | -2.9002322 | -0.0390788 |    0.0000 |        100.0 |

Table 1.1: Helium atom, cc-pVTZ: total energy, correlation energy, error
against FCI and share of the correlation energy recovered by each
method.

CISD, CCSD, CCSD(T) and FCI give the same energy, and MP2 recovers 84.8
% of the correlation energy. The reason is the number of electrons. With
only two electrons, no determinant can have more than two electrons
excited, so the FCI expansion *ends* with the doubles: CISD is already
FCI. In CCSD the products $`\tfrac{1}{2}T_2^2`$, $`T_1 T_2`$, … would
need three or four electrons to excite and vanish, so CCSD is also FCI,
and the triples correction (T) is exactly zero.

The remaining error is the basis set, not the method: the exact
non-relativistic energy of helium is -2.903724 Eh (literature value),
3.49 mEh below FCI/cc-pVTZ.

#### 1.2.1 MP2 by hand

The MP2 formula above needs only the HF orbital energies and the
integrals $`(ia|jb)`$ over occupied and virtual orbitals. PySCF’s
`ao2mo` transforms the atomic-orbital integrals into this block; the
formula is then one line of R. `mp2_by_hand()` is written for any
closed-shell molecule, with an optional frozen core:

``` r

mp2_by_hand <- function(mf, frozen = 0) {
  occ <- which(mf$mo_occ > 0)
  occ <- occ[occ > frozen]                     # skip frozen core orbitals
  vir <- which(mf$mo_occ == 0)
  C   <- mf$mo_coeff
  eps <- mf$mo_energy
  no <- length(occ); nv <- length(vir)
  # (ia|jb) as an (no*nv) x (no*nv) matrix; rows are i*nv + a in PySCF order,
  # which is g[a, i, b, j] for an R array (first index fastest)
  ovov <- ao2mo$general(mf$mol, list(C[, occ, drop = FALSE], C[, vir], C[, occ, drop = FALSE], C[, vir]),
                        compact = FALSE)
  g  <- array(ovov, c(nv, no, nv, no))         # g[a, i, b, j] = (ia|jb)
  gx <- aperm(g, c(3, 2, 1, 4))                # gx[a, i, b, j] = (ib|ja)
  d  <- outer(outer(outer(-eps[vir], eps[occ], "+"), -eps[vir], "+"), eps[occ], "+")
  sum(g * (2 * g - gx) / d)                    # d[a, i, b, j] = e_i + e_j - e_a - e_b
}
c(by_hand = mp2_by_hand(mf_he), PySCF = e_he[["MP2"]] - e_he[["HF"]])
```

        by_hand       PySCF
    -0.03313756 -0.03313756 

### 1.3 LiF: twelve electrons

Lithium fluoride at its experimental bond length (1.5639 Å) in the 6-31G
basis (18 functions). With Li 1s and F 1s frozen, 8 electrons are
correlated in 16 orbitals. Even this small problem has millions of
determinants (each spin: choose which 4 of the 16 orbitals hold the 4
electrons), against a few thousand with at most double excitations:

``` r

n_orb <- 16; n_alpha <- 4
c(FCI_determinants = choose(n_orb, n_alpha)^2,
  of_them_singles_and_doubles = 1 + 2 * n_alpha * (n_orb - n_alpha) +           # S
    2 * choose(n_alpha, 2) * choose(n_orb - n_alpha, 2) +                       # D (same spin)
    (n_alpha * (n_orb - n_alpha))^2)                                            # D (one of each)
```

               FCI_determinants of_them_singles_and_doubles
                        3312400                        3193 

``` r

mol_lif <- gto_M(atom = "Li 0 0 0; F 0 0 1.5639", basis = "6-31g",
                 symmetry = TRUE, verbose = 0)
mf_lif <- scf_RHF(mol_lif)
invisible(mf_lif$kernel())
t_lif <- system.time(e_lif <- run_methods(mf_lif, frozen = 2))[["elapsed"]]
c(MP2_by_hand = mp2_by_hand(mf_lif, frozen = 2), PySCF = e_lif[["MP2"]] - e_lif[["HF"]])
```

    MP2_by_hand       PySCF
     -0.1359277  -0.1359277 

``` r

c(seconds_all_methods_with_FCI = t_lif)
```

    seconds_all_methods_with_FCI
                           2.901 

``` r

knitr::kable(method_table(e_lif), digits = c(0, 7, 7, 3, 2), format.args = list(digits = 12))
```

| method  |    energy_Eh |  E_corr_Eh | error_mEh | recovered_pc |
|:--------|-------------:|-----------:|----------:|-------------:|
| HF      | -106.9208898 |  0.0000000 |   136.627 |         0.00 |
| MP2     | -107.0568175 | -0.1359277 |     0.699 |        99.49 |
| CISD    | -107.0506335 | -0.1297437 |     6.883 |        94.96 |
| CCSD    | -107.0555439 | -0.1346541 |     1.973 |        98.56 |
| CCSD(T) | -107.0570177 | -0.1361279 |     0.499 |        99.63 |
| FCI     | -107.0575165 | -0.1366267 |     0.000 |       100.00 |

Table 1.2: LiF, 6-31G, Li 1s and F 1s frozen: total energy, correlation
energy, error against FCI and share of the correlation energy recovered
by each method.

Now the methods differ ([Table 1.2](#tbl-lif-methods), compared with
[Table 1.1](#tbl-he-methods) in [Figure 1.1](#fig-recovered)). CISD
misses 5.0 % of the correlation energy, CCSD 1.4 %, and CCSD(T) comes
within 0.50 mEh of FCI. MP2 is close to FCI here, but this is partly
luck in a small basis: MP2 is not variational and its error has no fixed
sign.

``` r

rec <- rbind(cbind(system = "He (cc-pVTZ)", method_table(e_he)),
             cbind(system = "LiF (6-31G, frozen core)", method_table(e_lif)))
rec <- rec[rec$method != "HF", ]
rec$method <- factor(rec$method, levels = names(method_cols)[-1])
plot_ly(rec, x = ~method, y = ~recovered_pc, color = ~system,
        colors = c("#67a9cf", "#2166ac"), type = "bar",
        text = ~sprintf("%s<br>%.2f %%<br>error %.3f mEh", system, recovered_pc, error_mEh),
        hoverinfo = "text", textposition = "none") |>
  layout(yaxis = list(title = "correlation energy recovered (%)",
                      range = c(5 * floor(min(rec$recovered_pc) / 5) - 2, 102)),
         xaxis = list(title = ""), barmode = "group",
         legend = list(orientation = "h", y = 1.12))
```

Figure 1.1: Share of the correlation energy (FCI − HF in the same basis)
recovered by each method, for the helium atom (cc-pVTZ) and LiF (6-31G,
frozen core).

### 1.4 Why: the FCI wavefunction by excitation level

The FCI vector itself shows what is missing. For each determinant, count
how many electrons it has outside the HF occupied orbitals, and add up
the squared coefficients (the weights) per excitation level. In PySCF
the FCI vector is a matrix with one row per alpha string and one column
per beta string; `gen_occslst()` lists which orbitals each string
occupies ([Table 1.3](#tbl-lif-weights),
[Figure 1.2](#fig-lif-weights)):

``` r

cas    <- attr(e_lif, "casci")
civec  <- cas$ci                                  # 1820 x 1820 matrix
strs   <- fci$cistring$gen_occslst(0:15, 4L)      # occupied orbitals per string (0-based)
level1 <- rowSums(strs >= 4)                      # electrons outside the 4 HF orbitals
level  <- outer(level1, level1, "+")              # alpha + beta excitation level
w <- tapply(c(civec^2), c(level), sum)
weights <- data.frame(excitation = c("0 (HF)", "1 singles", "2 doubles", "3 triples",
                                     "4 quadruples", "5", "6", "7", "8")[as.integer(names(w)) + 1],
                      weight = as.numeric(w))
knitr::kable(weights, digits = 7)
```

| excitation   |    weight |
|:-------------|----------:|
| 0 (HF)       | 0.9563529 |
| 1 singles    | 0.0055910 |
| 2 doubles    | 0.0368754 |
| 3 triples    | 0.0003244 |
| 4 quadruples | 0.0008298 |
| 5            | 0.0000175 |
| 6            | 0.0000087 |
| 7            | 0.0000002 |
| 8            | 0.0000000 |

Table 1.3: LiF FCI wavefunction (6-31G, frozen core): sum of the squared
coefficients of the determinants with a given number of excited
electrons.

``` r

wpl <- weights[weights$weight > 1e-12, ]
wpl$excitation <- factor(wpl$excitation, levels = wpl$excitation)
wpl$in_cisd <- ifelse(seq_len(nrow(wpl)) <= 3, "in CISD", "missing from CISD")
plot_ly(wpl, x = ~excitation, y = ~weight, color = ~in_cisd,
        colors = c("#2166ac", "#d95f02"), type = "bar",
        text = ~sprintf("%s: %.2e", excitation, weight), hoverinfo = "text",
        textposition = "none") |>
  layout(yaxis = list(type = "log", title = "sum of c^2", exponentformat = "e"),
         xaxis = list(title = "excitation level"),
         legend = list(orientation = "h", y = 1.12))
```

Figure 1.2: LiF FCI wavefunction: weight of the determinants with a
given number of excited electrons (log scale).

The HF determinant carries 95.6 % of the wavefunction and the doubles
most of the rest. The important point is the next level: the
**quadruples weigh more than the triples**. Quadruple excitations are
mostly two independent pair excitations at once: two different electron
pairs, each moving into virtual orbitals of its own. CISD has no such
determinants. CCSD contains them through $`\tfrac{1}{2}T_2^2`$ without
any extra parameters, and (T) then adds the connected triples. This is
why the CCSD error is much smaller than the CISD error, and why CCSD(T)
is close to FCI.

The largest double-excitation amplitude of CCSD shows which pair
excitation dominates. In LiF it moves an electron pair out of a fluorine
2p lone pair of π symmetry (E1x/E1y are the two π components in PySCF’s
labels) into a π virtual orbital, also on fluorine: the F⁻-like lone
pairs correlate by spreading radially into the outer split-valence
functions. Amplitude indices count only the non-frozen orbitals, so 2 is
added to get the molecular orbital number ([Table 1.4](#tbl-lif-t2),
[Figure 1.3](#fig-lif-view)):

``` r

mycc <- attr(e_lif, "ccsd")
t2   <- mycc$t2                         # t2[i, j, a, b], non-frozen occupied x virtual
top  <- which(abs(t2) == max(abs(t2)), arr.ind = TRUE)[1, ]
nocc <- 6                               # doubly occupied orbitals of LiF (2 frozen + 4)
orb_i <- top[[1]] + 2; orb_a <- top[[3]] + nocc
labels <- unlist(pyscf_import("symm")$label_orb_symm(mol_lif, mol_lif$irrep_name,
                                                     mol_lif$symm_orb, mf_lif$mo_coeff))
knitr::kable(data.frame(role = c("from (occupied)", "to (virtual)"),
                        orbital = c(orb_i, orb_a), label = labels[c(orb_i, orb_a)],
                        energy = mf_lif$mo_energy[c(orb_i, orb_a)],
                        t2 = c(t2[top[1], top[2], top[3], top[4]], NA)),
             digits = c(0, 0, 0, 4, 5),
             col.names = c("role", "orbital", "symmetry", "energy (Eh)", "t~2~"))
```

| role            | orbital | symmetry | energy (Eh) |       t₂ |
|:----------------|--------:|:---------|------------:|---------:|
| from (occupied) |       5 | E1x      |     -0.4528 | -0.04321 |
| to (virtual)    |      15 | E1x      |      1.7010 |       NA |

Table 1.4: LiF: the two orbitals of the largest CCSD double-excitation
amplitude t₂, with their symmetry labels and HF orbital energies.

``` r

NGLVieweR_mole(mf_lif) |>
  addOrbital(mf_lif, orb_i, isolevel = 0.05, nx = 50, ny = 50, nz = 50, name = "occupied") |>
  addOrbital(mf_lif, orb_a, isolevel = 0.05, nx = 50, ny = 50, nz = 50, name = "virtual",
             color = c("#1b9e77", "#d95f02")) |>
  addVisibilityToggle("occupied", names = "occupied") |>
  addVisibilityToggle("virtual", names = "virtual", visible = FALSE)
```

Figure 1.3: LiF (Li left, F right): the occupied and the virtual orbital
of the largest CCSD pair amplitude ([Table 1.4](#tbl-lif-t2)), isovalue
0.05. Use the buttons to switch.

### 1.5 Size consistency: two helium atoms far apart

The missing quadruples have a direct, measurable consequence. Two helium
atoms 50 Å apart do not interact, so any sound method should give
exactly twice the energy of one atom. The exact wavefunction of the pair
contains the product “pair excitation on atom A *and* pair excitation on
atom B”, which is a quadruple excitation ([Table 1.5](#tbl-he2-size)):

``` r

mol_he2 <- gto_M(atom = "He 0 0 0; He 0 0 50", basis = "cc-pvtz", verbose = 0)
mf_he2  <- scf_RHF(mol_he2)
invisible(mf_he2$kernel())
e_he2 <- run_methods(mf_he2, triples = FALSE)
size <- data.frame(method = names(e_he2),
                   He2_Eh = unname(c(e_he2)),
                   twice_He_Eh = unname(2 * c(e_he)[names(e_he2)]))
size$difference_mEh <- 1000 * (size$He2_Eh - size$twice_He_Eh)
knitr::kable(size, digits = c(0, 7, 7, 4), format.args = list(digits = 12))
```

| method |     He2_Eh | twice_He_Eh | difference_mEh |
|:-------|-----------:|------------:|---------------:|
| HF     | -5.7223067 |  -5.7223067 |         0.0000 |
| MP2    | -5.7885818 |  -5.7885818 |         0.0000 |
| CISD   | -5.7998622 |  -5.8004643 |         0.6022 |
| CCSD   | -5.8004643 |  -5.8004643 |         0.0000 |
| FCI    | -5.8004643 |  -5.8004643 |         0.0000 |

Table 1.5: Two helium atoms 50 Å apart (cc-pVTZ): energy of the pair,
twice the energy of one atom, and the difference.

HF, MP2, CCSD and FCI are **size consistent**: the energy of
non-interacting parts adds up. CISD is not: the pair comes out 0.602 mEh
too high, because CISD cannot correlate both atoms at the same time. The
error grows with the number of fragments, which is the main reason why
coupled cluster replaced CI as the standard correlated method.

**Summary of the example.** For the two-electron helium atom, CISD, CCSD
and CCSD(T) all give the FCI energy, -2.9002322 Eh in cc-pVTZ, because
no determinant can have more than two excited electrons; MP2 recovers
84.8 % of the correlation energy ([Table 1.1](#tbl-he-methods)). In LiF,
with eight correlated electrons, the methods separate: CISD recovers
94.96 %, CCSD 98.56 % and CCSD(T) 99.63 %
([Table 1.2](#tbl-lif-methods), [Figure 1.1](#fig-recovered)). The FCI
wavefunction shows why: the quadruple excitations weigh more than the
triples ([Table 1.3](#tbl-lif-weights), [Figure 1.2](#fig-lif-weights)),
and CCSD contains them as products of pair excitations, while CISD has
none. The same products make CCSD size consistent, whereas CISD puts two
distant helium atoms 0.602 mEh above twice the atom
([Table 1.5](#tbl-he2-size)).

## 2 H₂ dissociation: RHF, UHF, MP2, CCSD and FCI

### 2.1 Why the bond is hard to break

In RHF both electrons of H₂ occupy the bonding orbital
$`\sigma_g \propto 1s_A + 1s_B`$. Multiplying out the doubly occupied
orbital shows what this wavefunction contains:

``` math
\sigma_g(1)\,\sigma_g(2) \propto
\underbrace{1s_A(1)1s_B(2) + 1s_B(1)1s_A(2)}_\text{covalent: H + H}
\; + \;
\underbrace{1s_A(1)1s_A(2) + 1s_B(1)1s_B(2)}_\text{ionic: H$^+$ + H$^-$} .
```

The covalent and ionic parts always have equal weight. Near the
equilibrium distance this is a reasonable compromise, but at large
distance the ionic part describes H⁺ + H⁻, which lies far above two
neutral atoms, so RHF dissociates to far too high an energy ([Section 7
of the HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#sec-uhf)
shows this, and the UHF solution).

The exact (FCI) wavefunction fixes this by mixing in the doubly excited
determinant $`\sigma_u^2`$, with $`\sigma_u \propto 1s_A - 1s_B`$:

``` math
\Psi_\text{FCI} = c_0\,\sigma_g^2 + c_d\,\sigma_u^2 + \dots
```

The ionic parts of $`\sigma_g^2`$ and $`\sigma_u^2`$ have the same sign,
the covalent parts opposite signs, so with $`c_d \to -c_0`$ the ionic
part cancels and only H + H remains. How the correlated methods handle
this:

- **RMP2** starts from RHF. Its largest term is the
  $`\sigma_g^2 \to \sigma_u^2`$ pair excitation,
  ``` math
  E^{(2)} \approx \frac{(gu|gu)^2}{2(\varepsilon_g - \varepsilon_u)} ,
  ```
  and as the atoms separate the two orbital energies approach each other
  while the exchange integral $`(gu|gu)`$ stays finite. The denominator
  goes to zero and the MP2 energy diverges.
- **UMP2** starts from the broken-symmetry UHF determinant (spin up on
  one atom, spin down on the other), which already dissociates
  correctly. Its orbital gap does not close, but the reference is spin
  contaminated in the intermediate region.
- **CCSD** is exact for any two-electron system (Section
  [1](#sec-he-lif)), at every distance. In intermediate normalisation
  the CCSD wavefunction $`e^{T_1+T_2}\Phi_0`$ has the coefficients
  $`c_{ij}^{ab}/c_0 = t_{ij}^{ab} + t_i^a t_j^b`$ (plus the exchange
  term), and for two electrons these are all the coefficients there are.

### 2.2 The potential energy curves

The 6-31G basis gives each H atom two s functions (four in the
molecule). `h2_point()` runs all methods at one distance. The
broken-symmetry UHF guess is the one used on the HF page: alpha in
$`(\sigma_g + \sigma_u)/\sqrt2`$ (on atom A), beta in
$`(\sigma_g - \sigma_u)/\sqrt2`$ (on atom B). Tight convergence
thresholds make the CCSD-FCI comparison meaningful at the nEh level:

``` r

basis_h2 <- "6-31g"
mol_H <- gto_M(atom = "H 0 0 0", basis = basis_h2, spin = 1L, verbose = 0)
E_H   <- scf_UHF(mol_H)$kernel()          # one electron: HF is exact in this basis

h2_point <- function(R) {
  mol <- gto_M(atom = sprintf("H 0 0 0; H 0 0 %.4f", R), basis = basis_h2, verbose = 0)
  rhf <- scf_RHF(mol); rhf$conv_tol <- 1e-12; rhf$kernel()
  C <- rhf$mo_coeff; n <- nrow(C)
  a <- (C[, 1] + C[, 2]) / sqrt(2)        # alpha guess, localised on one atom
  b <- (C[, 1] - C[, 2]) / sqrt(2)        # beta guess, on the other atom
  uhf <- scf_UHF(mol); uhf$conv_tol <- 1e-12
  uhf$kernel(dm0 = aperm(array(c(tcrossprod(a), tcrossprod(b)), c(n, n, 2)), c(3, 1, 2)))
  rmp2 <- mp_MP2(rhf); rmp2$kernel()      # MP2 on RHF
  ump2 <- mp_MP2(uhf); ump2$kernel()      # MP2 on UHF (PySCF picks UMP2)
  ccsd <- cc_CCSD(rhf)
  ccsd$conv_tol <- 1e-12; ccsd$conv_tol_normt <- 1e-10
  ccsd$kernel()
  res <- fci_FCI(rhf)$kernel()            # list(energy, CI vector)
  civec <- res[[2]]                       # rows: alpha strings, columns: beta strings
  data.frame(R = R, RHF = rhf$e_tot, UHF = uhf$e_tot, RMP2 = rmp2$e_tot,
             UMP2 = ump2$e_tot, CCSD = ccsd$e_tot, FCI = res[[1]],
             S2_UHF  = uhf$spin_square()[[1]],
             gap     = rhf$mo_energy[2] - rhf$mo_energy[1],
             RMP2_corr = rmp2$e_corr,
             t2_gu   = ccsd$t2[1, 1, 1, 1],           # sigma_g^2 -> sigma_u^2
             cd_c0   = civec[2, 2] / civec[1, 1],
             t2_gg   = ccsd$t2[1, 1, 2, 2],           # sigma_g^2 -> sigma_g'^2
             t1_gg   = ccsd$t1[1, 2],
             cgg_c0  = civec[3, 3] / civec[1, 1],
             c0_sq   = civec[1, 1]^2, cd_sq = civec[2, 2]^2)
}
```

``` r

t_scan <- system.time(
  scan2 <- do.call(rbind, lapply(round(seq(0.4, 5.0, by = 0.05), 2), h2_point))
)[["elapsed"]]
c(points = nrow(scan2), seconds = t_scan, two_H_atoms_Eh = 2 * E_H)
```

            points        seconds two_H_atoms_Eh
        93.0000000     12.4150000     -0.9964658 

``` r

meth2 <- c("RHF", "UHF", "RMP2", "UMP2", "CCSD", "FCI")
cols2 <- c(RHF = "#7f7f7f", UHF = "#b2abd2", RMP2 = "#e6ab02", UMP2 = "#a6761d",
           CCSD = "#1b9e77", FCI = "#2166ac")
plot_scan(scan2, methods = meth2, reference = "FCI", limits = c("2 E(H)" = 2 * E_H),
          range = c(-1.18, -0.70), difference_range = c(-40, 250), colors = cols2,
          linetypes = c(RHF = "solid", UHF = "solid", RMP2 = "solid", UMP2 = "dashed",
                        CCSD = "solid", FCI = "dotted"),
          xlab = "H-H distance R (Å)")
```

Figure 2.1: H₂, 6-31G. Top: potential energy curves from RHF, UHF, RMP2,
UMP2, CCSD and FCI, with the energy of two separate H atoms (dotted).
Bottom: error against FCI.

In [Figure 2.1](#fig-h2-curves) the FCI curve (thick, dotted) is hidden
under CCSD: the two never differ by more than 2e-11 Eh, which is
numerical noise at the level of the convergence thresholds. RHF
dissociates far too high. RMP2 corrects part of this near equilibrium,
but its curve has a maximum near 2.9 Å, turns down again and crosses
*below* the exact curve near 4.7 Å, an unphysical result. UMP2 follows
UHF to the correct limit, but where UHF starts to break spin symmetry
(the Coulson-Fischer point, here at 1.20 Å on the grid) it has a kink,
and in the intermediate region it is worse than at equilibrium.

``` r

re_de <- function(m) {
  k <- diatomic_constants(scan2$R, scan2[[m]], E_inf = 2 * E_H)
  c(k[c("R_e", "E_min", "D_e")], E_5A_minus_2H_mEh = 1000 * (scan2[[m]][scan2$R == 5] - 2 * E_H))
}
spec2 <- data.frame(method = meth2, t(sapply(meth2, re_de)), row.names = NULL)
spec2 <- rbind(spec2, data.frame(method = "experiment", R_e = 0.7414, E_min = NA,
                                 D_e = 0.1745, E_5A_minus_2H_mEh = NA))
knitr::kable(spec2, digits = c(0, 4, 6, 6, 2), format.args = list(digits = 10))
```

| method     |    R_e |     E_min |      D_e | E_5A_minus_2H_mEh |
|:-----------|-------:|----------:|---------:|------------------:|
| RHF        | 0.7299 | -1.126829 | 0.130363 |            245.08 |
| UHF        | 0.7299 | -1.126829 | 0.130363 |              0.00 |
| RMP2       | 0.7375 | -1.144141 | 0.147676 |            -22.04 |
| UMP2       | 0.7375 | -1.144141 | 0.147676 |              0.00 |
| CCSD       | 0.7462 | -1.151698 | 0.155232 |              0.00 |
| FCI        | 0.7462 | -1.151698 | 0.155232 |              0.00 |
| experiment | 0.7414 |        NA | 0.174500 |                NA |

Table 2.1: H₂, 6-31G: equilibrium bond length R_(e) (Å), minimum energy
(Eh) and well depth D_(e) (Eh) from a spline through the scan, and the
energy left at 5 Å relative to two H atoms (mEh); experiment in the last
row.

[Table 2.1](#tbl-h2-spectroscopic) gives the bond length $`R_e`$, the
minimum energy and the well depth $`D_e = 2E(\text{H}) - E(R_e)`$ for
each method (from a spline through the scan), and the energy left at 5 Å
relative to two atoms. Near equilibrium RHF and UHF are identical, and
so are RMP2 and UMP2. The correlated methods lengthen the bond and
deepen the well. FCI in this basis still underbinds compared with
experiment (0.1745 Eh, 4.75 eV) because 6-31G has no polarisation
functions; that error belongs to the basis, not the method. At 5 Å RHF
is 245 mEh too high and RMP2 22 mEh too *low*.

### 2.3 Why RMP2 fails and CCSD does not

The left panel of [Figure 2.2](#fig-h2-explain) shows the cause of the
RMP2 failure: the orbital gap $`\varepsilon_u - \varepsilon_g`$ shrinks
as the bond is stretched, and the RMP2 correlation energy grows without
bound. The right panel shows how the exact wavefunction changes: the
weight of the HF determinant $`\sigma_g^2`$ falls from almost 1 to one
half, while $`\sigma_u^2`$ rises towards one half. The CCSD amplitude
$`t_{gg}^{uu}`$ follows the FCI ratio $`c_d/c_0`$ exactly and goes to
-1, the covalent combination $`(\sigma_g^2 - \sigma_u^2)/\sqrt2`$:

``` r

left <- "orbital gap and RMP2 correlation energy (Eh)"
right <- "weight / amplitude"
series <- list(gap = c("ε(σu) - ε(σg)", left), RMP2_corr = c("RMP2 correlation energy", left),
               c0_sq = c("FCI weight σg²", right), cd_sq = c("FCI weight σu²", right),
               cd_c0 = c("FCI c_d / c_0", right), t2_gu = c("CCSD t2", right))
expl <- do.call(rbind, lapply(names(series), function(k)
  data.frame(R = scan2$R, value = scan2[[k]], series = series[[k]][1], panel = series[[k]][2])))
plot_method_comparison(expl, x = "R", y = "value", colour = "series", panel = "panel", ncol = 2,
                       colors = c("ε(σu) - ε(σg)" = "#2166ac", "RMP2 correlation energy" = "#e6ab02",
                                  "FCI weight σg²" = "#2166ac", "FCI weight σu²" = "#d95f02",
                                  "FCI c_d / c_0" = "#7570b3", "CCSD t2" = "#1b9e77"),
                       linetypes = c("ε(σu) - ε(σg)" = "solid", "RMP2 correlation energy" = "solid",
                                     "FCI weight σg²" = "solid", "FCI weight σu²" = "solid",
                                     "FCI c_d / c_0" = "solid", "CCSD t2" = "dotted"),
                       point_size = 0, xlab = "R (Å)", ylab = NULL)
```

Figure 2.2: H₂, 6-31G. Left: RHF orbital gap and RMP2 correlation
energy. Right: FCI weights of σg² and σu², and the CCSD amplitude t2
against the FCI ratio c_d/c_0.

The same check, coefficient by coefficient, at three distances. For the
excitation into the second σ_(g) orbital (σ_(g)′, from the outer 6-31G s
functions) the single excitation $`t_1`$ is not zero, and the FCI
coefficient equals $`t_2 + t_1^2`$, as the expansion of $`e^{T_1+T_2}`$
predicts ([Table 2.2](#tbl-h2-coefficients)):

``` r

pick <- scan2[scan2$R %in% c(0.75, 2.0, 4.0), ]
knitr::kable(data.frame(R = pick$R,
                        t2_sigma_u = pick$t2_gu, FCI_sigma_u = pick$cd_c0,
                        t2_plus_t1sq_sigma_g2 = pick$t2_gg + pick$t1_gg^2,
                        FCI_sigma_g2 = pick$cgg_c0),
             digits = 8, format.args = list(digits = 10))
```

|    R |  t2_sigma_u | FCI_sigma_u | t2_plus_t1sq_sigma_g2 | FCI_sigma_g2 |
|-----:|------------:|------------:|----------------------:|-------------:|
| 0.75 | -0.07900392 | -0.07900392 |           -0.05043546 |  -0.05043546 |
| 2.00 | -0.53438931 | -0.53438931 |           -0.00546224 |  -0.00546224 |
| 4.00 | -0.97575163 | -0.97575163 |            0.00709635 |   0.00709635 |

Table 2.2: H₂, 6-31G: CCSD amplitudes against FCI coefficients (relative
to c₀) at three distances, for σ_(g)² → σ_(u)² and for σ_(g)² → σ_(g)′²
(where the CCSD coefficient is t₂ + t₁²).

The CCSD and FCI wavefunctions are the same function, written once as an
exponential and once as a linear combination. For more than two
electrons this is no longer true, which is what Section [1](#sec-he-lif)
showed for LiF.

**Summary of the example.** Along the whole H₂ curve in 6-31G, CCSD
reproduces FCI to 2e-11 Eh, and both give $`R_e`$ = 0.7462 Å and $`D_e`$
= 0.1552 Eh (experiment 0.7414 Å and 0.1745 Eh;
[Figure 2.1](#fig-h2-curves), [Table 2.1](#tbl-h2-spectroscopic)). RHF
ends 245 mEh too high at 5 Å, and RMP2, built on it, turns down and ends
22 mEh too low, because its energy denominator closes as the orbital gap
shrinks ([Figure 2.2](#fig-h2-explain)). UMP2 dissociates correctly but
has a kink where UHF breaks spin symmetry. CCSD stays exact because for
two electrons its amplitudes reproduce every FCI coefficient
([Table 2.2](#tbl-h2-coefficients)).

## 3 Water: accuracy of the total energy against computational cost

### 3.1 Two kinds of error, and the price of reducing them

A calculation has two approximations: the **method** (how much of the
correlation energy it recovers) and the **basis set** (how well the
orbitals, and the correlated wavefunction, can be represented). Both
cost time. With $`N`$ basis functions, the formal cost grows as shown in
[Table 3.1](#tbl-cost-scaling).

| method     | formal cost | what it adds                           |
|------------|-------------|----------------------------------------|
| HF         | $`N^4`$     | mean field                             |
| MP2        | $`N^5`$     | pair correlation, perturbatively       |
| CISD, CCSD | $`N^6`$     | pair correlation, iteratively          |
| CCSD(T)    | $`N^7`$     | plus connected triples, perturbatively |
| FCI        | exponential | everything (in the basis)              |

Table 3.1: Formal cost of the methods with the number of basis functions
$`N`$.

Correlation also needs a larger basis than HF. The HF energy converges
roughly exponentially with the basis ([Section 3 of the HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#sec-basis-sets)),
but the correlation energy converges slowly, about as $`X^{-3}`$ for
cc-pV*X*Z, because the wavefunction has a cusp where two electrons meet
and Gaussian functions describe it poorly.

`water_methods()` runs all methods for one basis, with the O 1s orbital
frozen, and times each step as the median of three runs (single runs of
a few milliseconds are noisy). FCI is run where it fits easily (up to 13
basis functions). The CCSD(T) time includes the CCSD step it starts
from.

``` r

lib$num_threads()                          # threads PySCF uses for the timings
```

    [1] 4

``` r

median_time <- function(f, n = 3) {
  times <- numeric(n)
  for (k in seq_len(n)) times[k] <- system.time(res <- f())[["elapsed"]]
  list(result = res, time = median(times))
}

water_methods <- function(basis) {
  mol <- gto_M(atom = water, basis = basis, verbose = 0)
  hf   <- median_time(function() { x <- scf_RHF(mol); x$kernel(); x })
  mf   <- hf$result
  mp2  <- median_time(function() { x <- mp_MP2(mf, frozen = 1L);  x$kernel(); x$e_tot })
  cisd <- median_time(function() { x <- ci_CISD(mf, frozen = 1L); x$kernel(); x$e_tot })
  ccsd <- median_time(function() { x <- cc_CCSD(mf, frozen = 1L); x$kernel(); x })
  trip <- median_time(function() ccsd$result$ccsd_t())
  out <- data.frame(basis = basis, functions = mol$nao,
                    method = c("HF", "MP2", "CISD", "CCSD", "CCSD(T)"),
                    energy_Eh = c(mf$e_tot, mp2$result, cisd$result,
                                  ccsd$result$e_tot, ccsd$result$e_tot + trip$result),
                    time_s = c(hf$time, mp2$time, cisd$time, ccsd$time, ccsd$time + trip$time))
  if (mol$nao <= 13) {
    fci_e <- median_time(function() {
      x <- mcscf_CASCI(mf, as.integer(mol$nao - 1), 8L); x$verbose <- 0L; x$kernel(); x$e_tot
    })
    out <- rbind(out, data.frame(basis = basis, functions = mol$nao, method = "FCI",
                                 energy_Eh = fci_e$result, time_s = fci_e$time))
  }
  out$E_corr_Eh <- out$energy_Eh - mf$e_tot
  out$vs_CCSD_T_mEh <- 1000 * (out$energy_Eh - out$energy_Eh[out$method == "CCSD(T)"])
  out
}
```

### 3.2 One basis: cc-pVDZ

``` r

w_dz <- water_methods("cc-pvdz")
knitr::kable(w_dz[, -1], digits = c(0, 0, 7, 3, 7, 3), format.args = list(digits = 12))
```

| functions | method  |   energy_Eh | time_s |  E_corr_Eh | vs_CCSD_T_mEh |
|----------:|:--------|------------:|-------:|-----------:|--------------:|
|        24 | HF      | -76.0267721 |  0.031 |  0.0000000 |       214.269 |
|        24 | MP2     | -76.2284380 |  0.001 | -0.2016660 |        12.603 |
|        24 | CISD    | -76.2299658 |  0.020 | -0.2031937 |        11.075 |
|        24 | CCSD    | -76.2380047 |  0.043 | -0.2112327 |         3.036 |
|        24 | CCSD(T) | -76.2410412 |  0.051 | -0.2142692 |         0.000 |

Table 3.2: Water, cc-pVDZ (24 basis functions), O 1s frozen: total
energy, time (median of three runs), correlation energy and difference
to CCSD(T) for each method.

With 24 basis functions every method takes a fraction of a second
([Table 3.2](#tbl-water-dz)). MP2 already recovers most of the
correlation energy, CISD improves on it only slightly, and CCSD is still
about 3 mEh above CCSD(T). These differences are the *method* errors in
this basis. They say nothing yet about how close the numbers are to the
true energy.

### 3.3 All basis sets

``` r

bases3 <- c("sto-3g", "6-31g", "cc-pvdz", "cc-pvtz", "cc-pvqz")
t_all  <- system.time(w_all <- do.call(rbind, lapply(bases3, water_methods)))[["elapsed"]]
c(seconds_for_all_bases = t_all)
```

    seconds_for_all_bases
                   27.931 

The results are collected in four tables, one quantity each, with the
methods in rows and the basis sets in columns (number of basis functions
in parentheses): total energies ([Table 3.3](#tbl-water-energy)),
correlation energies ([Table 3.4](#tbl-water-corr)), differences to
CCSD(T) in the same basis ([Table 3.5](#tbl-water-vs-ccsdt)) and times
([Table 3.6](#tbl-water-time)).

``` r

wide <- function(col, scale = 1) {
  m <- tapply(scale * w_all[[col]], list(factor(w_all$method, levels = names(method_cols)),
                                         factor(w_all$basis, levels = bases3)), identity)
  m <- as.data.frame(m)
  colnames(m) <- sprintf("%s (%d)", bases3, tapply(w_all$functions, factor(w_all$basis, levels = bases3), unique))
  m
}
```

``` r

knitr::kable(wide("energy_Eh"), digits = 6, format.args = list(digits = 12))
```

|         | sto-3g (7) | 6-31g (13) | cc-pvdz (24) | cc-pvtz (58) | cc-pvqz (115) |
|:--------|-----------:|-----------:|-------------:|-------------:|--------------:|
| HF      | -74.963023 | -75.983974 |   -76.026772 |   -76.057127 |    -76.064792 |
| MP2     | -74.998469 | -76.111788 |   -76.228438 |   -76.318634 |    -76.347634 |
| CISD    | -75.011795 | -76.113203 |   -76.229966 |   -76.313836 |    -76.339225 |
| CCSD    | -75.012383 | -76.118446 |   -76.238005 |   -76.324546 |    -76.350799 |
| CCSD(T) | -75.012451 | -76.119431 |   -76.241041 |   -76.332194 |    -76.359794 |
| FCI     | -75.012500 | -76.119955 |           NA |           NA |            NA |

Table 3.3: Water, O 1s frozen: total energy (Eh) by method and basis
set; number of basis functions in parentheses.

``` r

knitr::kable(wide("E_corr_Eh"), digits = 6)
```

|         | sto-3g (7) | 6-31g (13) | cc-pvdz (24) | cc-pvtz (58) | cc-pvqz (115) |
|:--------|-----------:|-----------:|-------------:|-------------:|--------------:|
| HF      |   0.000000 |   0.000000 |     0.000000 |     0.000000 |      0.000000 |
| MP2     |  -0.035446 |  -0.127814 |    -0.201666 |    -0.261507 |     -0.282843 |
| CISD    |  -0.048772 |  -0.129228 |    -0.203194 |    -0.256708 |     -0.274433 |
| CCSD    |  -0.049360 |  -0.134471 |    -0.211233 |    -0.267419 |     -0.286008 |
| CCSD(T) |  -0.049428 |  -0.135456 |    -0.214269 |    -0.275067 |     -0.295003 |
| FCI     |  -0.049477 |  -0.135981 |           NA |           NA |            NA |

Table 3.4: Water, O 1s frozen: correlation energy E − E(HF) (Eh) by
method and basis set.

``` r

knitr::kable(wide("vs_CCSD_T_mEh"), digits = 2)
```

|         | sto-3g (7) | 6-31g (13) | cc-pvdz (24) | cc-pvtz (58) | cc-pvqz (115) |
|:--------|-----------:|-----------:|-------------:|-------------:|--------------:|
| HF      |      49.43 |     135.46 |       214.27 |       275.07 |        295.00 |
| MP2     |      13.98 |       7.64 |        12.60 |        13.56 |         12.16 |
| CISD    |       0.66 |       6.23 |        11.08 |        18.36 |         20.57 |
| CCSD    |       0.07 |       0.98 |         3.04 |         7.65 |          9.00 |
| CCSD(T) |       0.00 |       0.00 |         0.00 |         0.00 |          0.00 |
| FCI     |      -0.05 |      -0.52 |           NA |           NA |            NA |

Table 3.5: Water: difference to CCSD(T) in the same basis (mEh);
positive values lie above CCSD(T).

``` r

knitr::kable(wide("time_s"), digits = 3)
```

|         | sto-3g (7) | 6-31g (13) | cc-pvdz (24) | cc-pvtz (58) | cc-pvqz (115) |
|:--------|-----------:|-----------:|-------------:|-------------:|--------------:|
| HF      |      0.025 |      0.030 |        0.030 |        0.050 |         0.291 |
| MP2     |      0.001 |      0.002 |        0.001 |        0.005 |         0.048 |
| CISD    |      0.009 |      0.016 |        0.021 |        0.149 |         1.862 |
| CCSD    |      0.024 |      0.037 |        0.044 |        0.210 |         2.125 |
| CCSD(T) |      0.028 |      0.042 |        0.053 |        0.283 |         3.160 |
| FCI     |      0.007 |      0.348 |           NA |           NA |            NA |

Table 3.6: Water: computation time (s), median of three runs on the
threads shown above; the CCSD(T) time includes the CCSD step.

Reading the tables:

- **The basis matters more than the method.** Going from cc-pVDZ to
  cc-pVQZ changes the CCSD(T) energy ([Table 3.3](#tbl-water-energy)) by
  119 mEh, far more than the difference between any two correlated
  methods in one basis. STO-3G and 6-31G have so few functions that even
  FCI recovers less than half of the correlation energy found with
  cc-pVQZ.
- **The method error stabilises.** In the same basis
  ([Table 3.5](#tbl-water-vs-ccsdt)), CCSD lies about 8 mEh above
  CCSD(T) in the larger bases, and CISD further still. Where FCI is
  possible, CCSD(T) is within 0.52 mEh of it, which is why CCSD(T)
  serves as the reference.
- **MP2 improves with the basis relative to the other methods.** In
  STO-3G and 6-31G it is the worst correlated method, from cc-pVTZ on it
  lies below CISD, and in cc-pVQZ it recovers 96 % of the CCSD(T)
  correlation energy for a small fraction of the cost.
- **Cost grows steeply** ([Table 3.6](#tbl-water-time)). From cc-pVTZ to
  cc-pVQZ the number of functions doubles; the time grows by a factor of
  about 11 for CCSD(T) and 10 for MP2. For water these times are still
  seconds, but the same factors apply to larger molecules, where they
  decide what is affordable. Times of a few milliseconds mostly measure
  fixed overhead.

### 3.4 The complete-basis-set limit

The basis-set error can be removed by extrapolation. For HF we use the
three-point exponential formula of the HF page with cc-pVTZ, cc-pVQZ and
cc-pV5Z (HF alone in cc-pV5Z takes about two seconds). For the
correlation energy the $`X^{-3}`$ behaviour gives a two-point formula
from cc-pVTZ ($`X = 3`$) and cc-pVQZ ($`X = 4`$), with the results in
[Table 3.7](#tbl-water-cbs):

``` math
E_\text{corr}^\text{CBS} = \frac{X^3 E_\text{corr}(X) - Y^3 E_\text{corr}(Y)}{X^3 - Y^3} .
```

``` r

E_hf <- c(w_all$energy_Eh[w_all$method == "HF" & w_all$basis == "cc-pvtz"],
          w_all$energy_Eh[w_all$method == "HF" & w_all$basis == "cc-pvqz"],
          local({ mf5 <- scf_RHF(gto_M(atom = water, basis = "cc-pv5z", verbose = 0)); mf5$kernel() }))
E_hf_cbs <- cbs_extrapolate(E_hf, X = 3:5, type = "hf")     # three-point formula
corr <- function(m, b) w_all$E_corr_Eh[w_all$method == m & w_all$basis == b]
cbs <- data.frame(method = c("MP2", "CISD", "CCSD", "CCSD(T)"))
cbs$E_corr_TZ  <- sapply(cbs$method, corr, b = "cc-pvtz")
cbs$E_corr_QZ  <- sapply(cbs$method, corr, b = "cc-pvqz")
cbs$E_corr_CBS <- cbs_extrapolate(cbind(cbs$E_corr_TZ, cbs$E_corr_QZ), X = c(3, 4))
cbs$E_CBS_Eh   <- E_hf_cbs + cbs$E_corr_CBS
c(E_HF_limit = E_hf_cbs)
```

    E_HF_limit
     -76.06799 

``` r

knitr::kable(cbs, digits = 6, format.args = list(digits = 12),
             col.names = c("method", "E~corr~ TZ", "E~corr~ QZ", "E~corr~ CBS", "E CBS"))
```

| method  | E_(corr) TZ | E_(corr) QZ | E_(corr) CBS |      E CBS |
|:--------|------------:|------------:|-------------:|-----------:|
| MP2     |   -0.261507 |   -0.282843 |    -0.298412 | -76.366399 |
| CISD    |   -0.256708 |   -0.274433 |    -0.287368 | -76.355355 |
| CCSD    |   -0.267419 |   -0.286008 |    -0.299573 | -76.367560 |
| CCSD(T) |   -0.275067 |   -0.295003 |    -0.309551 | -76.377538 |

Table 3.7: Water: correlation energies in cc-pVTZ and cc-pVQZ, their X⁻³
extrapolation to the complete basis set (CBS), and the CBS total energy
with the HF limit (Eh).

All the calculations so far keep the O 1s electrons frozen. Their
correlation (core and core-valence) needs basis functions that the
cc-pVXZ sets lack; the cc-pCVXZ sets on oxygen add them. The core
correction is the difference between all-electron and frozen-core
CCSD(T) in these bases, extrapolated in the same way:

``` r

core_corr <- function(X) {
  mol <- gto_M(atom = water, verbose = 0,
               basis = list(O = sprintf("cc-pcv%sz", X), H = sprintf("cc-pv%sz", X)))
  mf <- scf_RHF(mol); mf$kernel()
  e <- sapply(list(1L, NULL), function(frz) {
    x <- cc_CCSD(mf, frozen = frz); x$kernel(); x$e_tot + x$ccsd_t()
  })
  c(functions = mol$nao, core_mEh = 1000 * (e[2] - e[1]))
}
t_core <- system.time(core <- rbind(TZ = core_corr("t"), QZ = core_corr("q")))[["elapsed"]]
core
```

       functions  core_mEh
    TZ        71 -54.11161
    QZ       144 -59.66273

``` r

E_core_cbs <- cbs_extrapolate(core[, "core_mEh"], X = c(3, 4)) / 1000
c(core_correction_CBS_Eh = E_core_cbs, seconds = t_core)
```

    core_correction_CBS_Eh                seconds
               -0.06371355            24.12900000 

``` r

E_exact <- -76.438   # approximate exact non-relativistic energy (literature value)
budget <- data.frame(
  step = c("HF limit", "+ valence correlation, CCSD(T)/CBS", "+ O 1s correlation",
           "estimate", "approximate exact (literature)"),
  energy_Eh = c(E_hf_cbs, cbs$E_corr_CBS[4], E_core_cbs,
                E_hf_cbs + cbs$E_corr_CBS[4] + E_core_cbs, E_exact))
knitr::kable(budget, digits = 6, format.args = list(digits = 12))
```

| step                                |  energy_Eh |
|:------------------------------------|-----------:|
| HF limit                            | -76.067987 |
| \+ valence correlation, CCSD(T)/CBS |  -0.309551 |
| \+ O 1s correlation                 |  -0.063714 |
| estimate                            | -76.441252 |
| approximate exact (literature)      | -76.438000 |

Table 3.8: Water: the total energy built up from the HF limit, the
valence CCSD(T) correlation energy at the basis-set limit and the O 1s
correlation, against the approximate exact non-relativistic energy (Eh).

The correlation gap of about 0.37 Eh that ended [Section 3 of the HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#sec-basis-sets)
is now closed ([Table 3.8](#tbl-water-budget)): HF limit, valence
CCSD(T) correlation at the basis-set limit and the core correlation
together give -76.4413 Eh, within 3 mEh of the literature estimate. The
remaining difference is of the size of what is still left out or
uncertain: excitations beyond (T), the two extrapolations, the geometry,
and the reference value itself.

### 3.5 Accuracy of the total energy against computational cost

[Figure 3.1](#fig-water-tradeoff) combines both errors. Each point is
one method in one basis, placed by its time and by its error against the
best frozen-core estimate, CCSD(T)/CBS (the core correction is left out
because no point includes it). Lines join the same method across basis
sets:

``` r

E_ref <- cbs$E_CBS_Eh[4]
w_all$error_mEh <- 1000 * (w_all$energy_Eh - E_ref)
w_all$abs_error_mEh <- abs(w_all$error_mEh)
w_all$time_plot_s <- pmax(w_all$time_s, 1e-4)        # log axis: the fastest runs take < 0.1 ms
w_all$basis_f <- factor(w_all$basis, levels = bases3)
plot_method_comparison(w_all, x = "time_plot_s", y = "abs_error_mEh", colour = "method",
                       shape = "basis_f", colors = method_cols, x_log = TRUE, y_log = TRUE,
                       hover = c("basis", "functions", "energy_Eh", "time_s"),
                       reference = data.frame(value = 1.6, label = "1 kcal/mol", linetype = "dotted"),
                       xlab = "computation time (s)", ylab = "|E - E(CCSD(T)/CBS)| (mEh)")
```

Figure 3.1: Water: error of the total energy against frozen-core
CCSD(T)/CBS versus computation time (both log scales). Symbols mark the
basis, colours the method. Dotted line: 1 kcal/mol (1.6 mEh).

No calculation here reaches 1 kcal/mol in the *total* energy: even
CCSD(T)/cc-pVQZ is 18 mEh above its own basis-set limit. Chemistry,
however, depends on energy *differences* (reaction energies, barriers,
binding energies), and much of the basis-set error cancels in them when
all species are treated alike. That is why moderate basis sets,
extrapolation and MP2 or CCSD(T) are useful in practice, and why the
choice is a balance between cost and the accuracy the question needs.

**Summary of the example.** For water, the basis set changes the total
energy far more than the choice among correlated methods: CCSD(T) drops
by 119 mEh from cc-pVDZ to cc-pVQZ ([Table 3.3](#tbl-water-energy)),
while within one basis CCSD stays a few mEh above CCSD(T), which is
itself within 0.52 mEh of FCI where FCI is possible
([Table 3.5](#tbl-water-vs-ccsdt)). CCSD(T)/cc-pVQZ took 3.2 s
([Table 3.6](#tbl-water-time)). Extrapolation to the basis-set limit
plus the O 1s correlation gives -76.4413 Eh, within 3 mEh of the
literature estimate ([Table 3.7](#tbl-water-cbs),
[Table 3.8](#tbl-water-budget)). No calculation reaches 1 kcal/mol in
the total energy ([Figure 3.1](#fig-water-tradeoff)); useful accuracy
comes from error cancellation in energy differences.

## 4 Helium dimer: London dispersion

### 4.1 A bond made of correlation

Two helium atoms attract each other only very weakly: the potential well
is about 35 µEh deep (11 K) at about 2.97 Å, which is why helium
liquefies only at 4.2 K. The attraction is **London dispersion**. The
electron cloud of each atom fluctuates, the instantaneous dipole of one
atom polarises the other, and the two fluctuations are correlated so
that the atoms attract. At long range the energy goes as

``` math
E_\text{int}(R) \approx -\frac{C_6}{R^6} ,
```

with $`C_6 = 1.461`$ Eh $`a_0^6`$ for helium (literature value, $`a_0`$
the Bohr radius).

HF cannot describe this at all. In HF each electron moves in the
*average* field of the others, and the average charge distribution of a
helium atom is spherical, with no dipole to interact with. HF sees only
the Pauli repulsion of the two closed shells, so its curve is repulsive
everywhere. In the language of Section [1](#sec-he-lif), dispersion is a
pair excitation in which one electron is excited on atom A and one on
atom B *at the same time*: a double excitation of the dimer, which MP2
includes to second order and CCSD(T) much more completely.

The **interaction energy** is the energy of the dimer minus that of the
separated atoms:

``` math
E_\text{int}(R) = E_{AB}(R) - E_A - E_B .
```

Because the well is only tens of µEh deep, this page uses µEh (1 µEh =
10⁻⁶ Eh; 1 µEh corresponds to 0.316 K) for the interaction energies, and
tight convergence thresholds.

### 4.2 Basis-set superposition error and the counterpoise correction

In the dimer each atom can also use the basis functions of its
neighbour, and this lowers its energy, by an amount that has nothing to
do with the interaction. The interaction then comes out too attractive:
the **basis-set superposition error** (BSSE). It is largest in small
basis sets and disappears only in the complete basis.

The **counterpoise (CP) correction** of Boys and Bernardi computes the
atoms in the full dimer basis. Atom B is replaced by a *ghost atom*: its
basis functions stay at its position, but its nucleus and electrons are
removed. In PySCF a ghost atom is written `ghost-He`:

``` math
E_\text{int}^\text{CP}(R) = E_{AB}(R) - E_{A}^{AB}(R) - E_{B}^{AB}(R) ,
```

where the superscript $`AB`$ means “in the dimer basis”. For He₂ the two
ghost calculations are identical by symmetry, so one is enough. The
uncorrected and the CP-corrected interaction energies approach the same
basis-set limit from below and from above.

`he2_energies()` returns the HF, MP2 and CCSD(T) energies of one system,
and `he2_point()` the interaction energies with and without the CP
correction at one distance:

``` r

he2_energies <- function(atom, basis) {
  mol <- gto_M(atom = atom, basis = basis, verbose = 0)
  mf <- scf_RHF(mol); mf$conv_tol <- 1e-11; mf$kernel()
  mymp <- mp_MP2(mf); mymp$kernel()
  mycc <- cc_CCSD(mf); mycc$conv_tol <- 1e-10; mycc$kernel()
  c(HF = mf$e_tot, MP2 = mymp$e_tot, "CCSD(T)" = mycc$e_tot + mycc$ccsd_t())
}

he2_point <- function(R, basis, E_atom) {
  E_dimer <- he2_energies(sprintf("He 0 0 0; He 0 0 %.4f", R), basis)
  E_ghost <- he2_energies(sprintf("He 0 0 0; ghost-He 0 0 %.4f", R), basis)
  rbind(data.frame(R = R, basis = basis, cp = "CP corrected", method = names(E_dimer),
                   E_int_uEh = 1e6 * (E_dimer - 2 * E_ghost)),
        data.frame(R = R, basis = basis, cp = "uncorrected", method = names(E_dimer),
                   E_int_uEh = 1e6 * (E_dimer - 2 * E_atom)))
}

he2_curve <- function(basis, R_values) {
  E_atom <- he2_energies("He 0 0 0", basis)        # free atom in its own basis
  do.call(rbind, lapply(R_values, he2_point, basis = basis, E_atom = E_atom))
}
```

The scans: aug-cc-pVDZ and aug-cc-pVTZ from 2.3 to 6 Å, and aug-cc-pVQZ
(about 2 s per distance) on a shorter grid around the minimum:

``` r

R_full <- c(seq(2.3, 4.0, by = 0.1), 4.5, 5.0, 5.5, 6.0)
R_near <- seq(2.6, 3.6, by = 0.1)
t_he2 <- system.time({
  he2 <- rbind(he2_curve("aug-cc-pvdz", R_full),
               he2_curve("aug-cc-pvtz", R_full),
               he2_curve("aug-cc-pvqz", R_near))
})[["elapsed"]]
c(seconds = t_he2)
```

    seconds
     37.494 

### 4.3 HF, MP2 and CCSD(T)

The CP-corrected curves in aug-cc-pVTZ ([Figure 4.1](#fig-he2-methods)),
with the accurate literature minimum (R_(e) = 2.968 Å, D_(e) = 34.8 µEh,
11.0 K) as a cross:

``` r

meth4 <- c(HF = "#7f7f7f", MP2 = "#e6ab02", "CCSD(T)" = "#7570b3")
d <- he2[he2$basis == "aug-cc-pvtz" & he2$cp == "CP corrected" & he2$E_int_uEh <= 60, ]
plot_method_comparison(d, x = "R", y = "E_int_uEh", colour = "method", colors = meth4,
                       point_size = 1.5, reference = data.frame(value = 0, label = "", linetype = "solid"),
                       marks = data.frame(x = 2.968, y = -34.8,
                                          label = "literature: R_e 2.968 Å, D_e 34.8 µEh (11.0 K)"),
                       xlab = "He-He distance R (Å)", ylab = "interaction energy (µEh)")
```

Figure 4.1: He₂ interaction energy from HF, MP2 and CCSD(T),
counterpoise corrected, aug-cc-pVTZ. Cross: accurate literature minimum.

HF is repulsive at every distance. MP2 binds, but only about half as
strongly as the accurate curve. CCSD(T) comes much closer; the rest of
the gap is mostly the basis set, as [Figure 4.2](#fig-he2-bsse) shows.

### 4.4 The basis-set superposition error

CCSD(T) in the three basis sets, CP corrected (solid) and uncorrected
(dashed), in [Figure 4.2](#fig-he2-bsse), and the depth and position of
each minimum in [Table 4.1](#tbl-he2-minima):

``` r

basis4 <- c("aug-cc-pvdz" = "#a6cee3", "aug-cc-pvtz" = "#1f78b4", "aug-cc-pvqz" = "#08306b")
curves <- as.vector(t(outer(names(basis4), c("CP corrected", "uncorrected"), paste, sep = ", ")))
d <- he2[he2$method == "CCSD(T)" & he2$R <= 4.5 & he2$E_int_uEh <= 40, ]
d$curve <- factor(paste(d$basis, d$cp, sep = ", "), levels = curves)
plot_method_comparison(d, x = "R", y = "E_int_uEh", colour = "curve",
                       colors = setNames(rep(basis4, each = 2), curves),
                       linetypes = setNames(rep(c("solid", "dashed"), 3), curves), point_size = 0,
                       marks = data.frame(x = 2.968, y = -34.8, label = "accurate minimum"),
                       xlab = "He-He distance R (Å)", ylab = "CCSD(T) interaction energy (µEh)")
```

Figure 4.2: He₂ CCSD(T) interaction energy in three basis sets, with
(solid) and without (dashed) the counterpoise correction.

``` r

he2_min <- function(dd) {
  k <- diatomic_constants(dd$R, dd$E_int_uEh)
  data.frame(R_e = k[["R_e"]], D_e_uEh = -k[["E_min"]])
}
keys <- unique(he2[he2$method != "HF", c("basis", "method", "cp")])
mins <- do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
  dd <- merge(he2, keys[k, ])
  cbind(keys[k, ], he2_min(dd[order(dd$R), ]))
}))
mins <- mins[order(mins$method, mins$cp, match(mins$basis, names(basis4))), ]
mins$D_e_K <- mins$D_e_uEh * 0.3157751              # 1 µEh = 0.3157751 K
rownames(mins) <- NULL
knitr::kable(mins, digits = c(0, 0, 0, 3, 2, 2))
```

| basis       | method  | cp           |   R_e | D_e_uEh | D_e_K |
|:------------|:--------|:-------------|------:|--------:|------:|
| aug-cc-pvdz | CCSD(T) | CP corrected | 3.179 |   18.58 |  5.87 |
| aug-cc-pvtz | CCSD(T) | CP corrected | 3.041 |   27.11 |  8.56 |
| aug-cc-pvqz | CCSD(T) | CP corrected | 3.011 |   29.64 |  9.36 |
| aug-cc-pvdz | CCSD(T) | uncorrected  | 3.002 |   42.33 | 13.37 |
| aug-cc-pvtz | CCSD(T) | uncorrected  | 3.016 |   31.31 |  9.89 |
| aug-cc-pvqz | CCSD(T) | uncorrected  | 2.986 |   32.15 | 10.15 |
| aug-cc-pvdz | MP2     | CP corrected | 3.262 |   12.69 |  4.01 |
| aug-cc-pvtz | MP2     | CP corrected | 3.132 |   17.98 |  5.68 |
| aug-cc-pvqz | MP2     | CP corrected | 3.102 |   19.67 |  6.21 |
| aug-cc-pvdz | MP2     | uncorrected  | 3.046 |   36.24 | 11.44 |
| aug-cc-pvtz | MP2     | uncorrected  | 3.105 |   22.35 |  7.06 |
| aug-cc-pvqz | MP2     | uncorrected  | 3.060 |   22.42 |  7.08 |

Table 4.1: He₂: position R_(e) (Å) and depth D_(e) (µEh and K) of the
minimum of each MP2 and CCSD(T) curve, with and without the counterpoise
correction, from a spline through the scan.

The uncorrected interaction energies are too attractive, by a factor of
about 2.3 in aug-cc-pVDZ: in such a weak bond the BSSE is as large as
the binding itself. The CP-corrected well deepens steadily with the
basis, while the uncorrected one drops from far too deep in aug-cc-pVDZ
to about the same depth in the two larger bases. The gap between them,
the BSSE at the minimum, shrinks from 23.8 to 2.5 µEh. That the
uncorrected aug-cc-pVQZ value lies closer to the accurate one is luck:
there the overbinding from the BSSE cancels part of the remaining method
and basis errors. CCSD(T)/aug-cc-pVQZ with CP gives D_(e) = 29.6 µEh,
still below the accurate 34.8 µEh: the remaining basis-set error and the
excitations beyond (T) both contribute. Dispersion needs both a high
level of correlation and a large, diffuse basis set.

### 4.5 The long-range tail

At large distances, multiplying the interaction energy by $`R^6`$ (in
bohr) should approach the constant $`C_6`$. The higher terms
($`-C_8/R^8`$, …) make the product larger at shorter distances
([Figure 4.3](#fig-he2-c6)):

``` r

bohr <- 0.52917721                        # Å per bohr
tail <- he2[he2$basis == "aug-cc-pvtz" & he2$cp == "CP corrected" &
            he2$method != "HF" & he2$R >= 3.5, ]
tail$minus_E_R6 <- -tail$E_int_uEh * 1e-6 * (tail$R / bohr)^6
plot_method_comparison(tail, x = "R", y = "minus_E_R6", colour = "method",
                       colors = meth4[c("MP2", "CCSD(T)")], point_size = 2,
                       reference = data.frame(value = 1.461, label = "C6 (literature)",
                                              linetype = "dotted"),
                       xlab = "He-He distance R (Å)", ylab = "-E_int R^6 (Eh a0^6)")
```

Figure 4.3: He₂: −E_int R⁶ (Eh a₀⁶) from the counterpoise-corrected MP2
and CCSD(T) curves in aug-cc-pVTZ; dotted line: C₆ = 1.461 Eh a₀⁶
(literature).

At 6 Å the CCSD(T) product is 1.52 Eh $`a_0^6`$, close to the literature
$`C_6`$, so the calculated tail has the London form with about the right
strength. MP2 gives a somewhat smaller value.

**Summary of the example.** HF is repulsive at every He–He distance; the
binding of He₂ is pure correlation ([Figure 4.1](#fig-he2-methods)).
With the counterpoise correction CCSD(T) binds by 29.6 µEh in
aug-cc-pVQZ, against the accurate 34.8 µEh, and MP2 by much less
([Table 4.1](#tbl-he2-minima)). Without the correction the basis-set
superposition error is as large as the binding in aug-cc-pVDZ and
shrinks to 2.5 µEh in aug-cc-pVQZ ([Figure 4.2](#fig-he2-bsse)). The
long-range tail follows the London law, with −E_(int)R⁶ = 1.52 Eh a₀⁶ at
6 Å against C₆ = 1.461 ([Figure 4.3](#fig-he2-c6)).

## 5 Ionisation energies

### 5.1 Four ways to remove an electron

The first (vertical) ionisation energy is the energy needed to remove
one electron without changing the geometry:
$`\text{IE} = E(\text{M}^+) - E(\text{M})`$. There are several ways to
compute it:

- **Koopmans’ theorem**: $`\text{IE} \approx -\varepsilon_\text{HOMO}`$,
  the HF orbital energy of the highest occupied orbital. No second
  calculation is needed, but the other electrons are assumed to keep
  their orbitals (*frozen orbitals*) when one is removed.
- **ΔSCF**: two separate HF calculations, RHF for the molecule and UHF
  for the cation, and their energy difference. The remaining electrons
  can now *relax* (contract towards the hole), which lowers the cation
  energy, but correlation is missing in both.
- **ΔMP2, ΔCCSD(T)**: the same difference with correlated energies. The
  molecule has one electron more and therefore more correlation energy
  than the cation, so correlation *raises* the IE.
- **EOM-IP-CCSD** (equation-of-motion coupled cluster for ionisation)
  starts from the CCSD of the neutral molecule and finds the energies of
  the ionised states directly as eigenvalues, several at once. It treats
  relaxation and correlation together without a separate calculation for
  the cation.

This gives the classic picture of why Koopmans’ theorem works better
than it should:

``` math
\text{IE}_\text{exact} \approx \underbrace{-\varepsilon_\text{HOMO}}_\text{Koopmans}
 \; \underbrace{-\; E_\text{relax}}_{\text{lowers IE}}
 \; \underbrace{+\; \Delta E_\text{corr}}_{\text{raises IE}} .
```

Relaxation and correlation have opposite signs and partly cancel.

All calculations use aug-cc-pVTZ (its diffuse functions describe the
outer, loosely bound part of the electron density, from which the
electron is removed), with the 1s core frozen in the correlated methods.
The experimental values are *vertical* IEs from photoelectron spectra.
For NH₃ this matters: the cation is planar, so the adiabatic IE (10.07
eV) is much lower than the vertical one (10.82 eV).

``` r

# NH3: N-H 1.012 Å, H-N-H 106.7° (experimental); N on the z axis.
# For three bonds at angle a to the axis, cos(HNH) = 1 - 1.5 sin(a)^2
nh3 <- local({
  r <- 1.012; hnh <- 106.7 * pi / 180
  a <- asin(sqrt((1 - cos(hnh)) / 1.5))
  phi <- 2 * pi * (0:2) / 3
  paste(c("N 0 0 0", sprintf("H %.6f %.6f %.6f", r * sin(a) * cos(phi),
                             r * sin(a) * sin(phi), -r * cos(a))), collapse = "; ")
})
ie_systems <- list(Ne = "Ne 0 0 0", H2O = water, NH3 = nh3)
# Experimental vertical first ionisation energies (eV, literature values)
ie_exp_eV <- c(Ne = 21.565, H2O = 12.62, NH3 = 10.82)
hartree_eV <- 27.211386
ie_exp <- ie_exp_eV / hartree_eV          # in Eh
```

`ie_methods()` runs everything for one molecule: RHF and UHF, the MP2
and CCSD(T) energies of both, and three EOM-IP-CCSD roots:

``` r

ie_methods <- function(atom, basis = "aug-cc-pvtz") {
  mol0 <- gto_M(atom = atom, basis = basis, verbose = 0)
  mol1 <- gto_M(atom = atom, basis = basis, charge = 1L, spin = 1L, verbose = 0)
  neu <- scf_RHF(mol0); neu$conv_tol <- 1e-10; neu$kernel()
  cat <- scf_UHF(mol1); cat$conv_tol <- 1e-10; cat$kernel()
  eps_occ <- neu$mo_energy[neu$mo_occ > 0]
  mp_n <- mp_MP2(neu, frozen = 1L); mp_n$kernel()
  mp_c <- mp_MP2(cat, frozen = 1L); mp_c$kernel()
  cc_n <- cc_CCSD(neu, frozen = 1L); cc_n$kernel()
  cc_c <- cc_CCSD(cat, frozen = 1L); cc_c$kernel()
  eom  <- unlist(cc_n$ipccsd(nroots = 3L)[[1]])    # three lowest ionised states
  list(IE = c(Koopmans      = -tail(eps_occ, 1),
              "ΔSCF"        = cat$e_tot - neu$e_tot,
              "ΔMP2"        = mp_c$e_tot - mp_n$e_tot,
              "ΔCCSD(T)"    = (cc_c$e_tot + cc_c$ccsd_t()) - (cc_n$e_tot + cc_n$ccsd_t()),
              "EOM-IP-CCSD" = eom[1]),
       koopmans3 = -rev(tail(eps_occ, 3)), eom3 = eom,
       S2_cation = cat$spin_square()[[1]], functions = mol0$nao,
       neutral = neu, cation = cat)
}
t_ie <- system.time(ie <- lapply(ie_systems, ie_methods))[["elapsed"]]
c(seconds = t_ie)
```

    seconds
     65.388 

``` r

knitr::kable(data.frame(molecule = names(ie),
                        functions = sapply(ie, `[[`, "functions"),
                        S2 = sapply(ie, `[[`, "S2_cation")),
             digits = c(0, 0, 4), row.names = FALSE,
             col.names = c("molecule", "basis functions", "⟨S^2^⟩ cation"))
```

| molecule | basis functions | ⟨S²⟩ cation |
|:---------|----------------:|------------:|
| Ne       |              46 |      0.7526 |
| H2O      |              92 |      0.7570 |
| NH3      |             115 |      0.7579 |

Table 5.1: Number of basis functions (aug-cc-pVTZ) and ⟨S²⟩ of the UHF
cation for the three molecules.

The cations are doublets ($`\langle S^2 \rangle`$ = 0.75 for a pure
doublet); the UHF values are close to that, so spin contamination is
small ([Table 5.1](#tbl-ie-cations)).

### 5.2 Results

The first ionisation energies of the three molecules by every method,
with the error against experiment, are in [Table 5.2](#tbl-ie) and
[Figure 5.1](#fig-ie).

``` r

ie_tab <- do.call(rbind, lapply(names(ie), function(m)
  data.frame(molecule = m, method = names(ie[[m]]$IE), IE_Eh = unname(ie[[m]]$IE),
             error_mEh = 1000 * (unname(ie[[m]]$IE) - ie_exp[[m]]))))
exp_rows <- data.frame(molecule = names(ie_exp), method = "experiment",
                       IE_Eh = unname(ie_exp), error_mEh = 0)
ie_tab <- rbind(ie_tab, exp_rows)
ie_tab <- ie_tab[order(match(ie_tab$molecule, names(ie_exp))), ]
ie_tab$note <- ifelse(ie_tab$method == "experiment",
                      sprintf("%.3f eV, vertical", ie_exp_eV[ie_tab$molecule]), "")
rownames(ie_tab) <- NULL
knitr::kable(ie_tab, digits = c(0, 0, 4, 1, 0))
```

| molecule | method      |  IE_Eh | error_mEh | note                |
|:---------|:------------|-------:|----------:|:--------------------|
| Ne       | Koopmans    | 0.8512 |      58.7 |                     |
| Ne       | ΔSCF        | 0.7237 |     -68.8 |                     |
| Ne       | ΔMP2        | 0.7961 |       3.6 |                     |
| Ne       | ΔCCSD(T)    | 0.7886 |      -3.9 |                     |
| Ne       | EOM-IP-CCSD | 0.7837 |      -8.8 |                     |
| Ne       | experiment  | 0.7925 |       0.0 | 21.565 eV, vertical |
| H2O      | Koopmans    | 0.5103 |      46.6 |                     |
| H2O      | ΔSCF        | 0.4038 |     -60.0 |                     |
| H2O      | ΔMP2        | 0.4730 |       9.2 |                     |
| H2O      | ΔCCSD(T)    | 0.4660 |       2.3 |                     |
| H2O      | EOM-IP-CCSD | 0.4630 |      -0.8 |                     |
| H2O      | experiment  | 0.4638 |       0.0 | 12.620 eV, vertical |
| NH3      | Koopmans    | 0.4295 |      31.9 |                     |
| NH3      | ΔSCF        | 0.3450 |     -52.6 |                     |
| NH3      | ΔMP2        | 0.4036 |       5.9 |                     |
| NH3      | ΔCCSD(T)    | 0.4004 |       2.8 |                     |
| NH3      | EOM-IP-CCSD | 0.3991 |       1.5 |                     |
| NH3      | experiment  | 0.3976 |       0.0 | 10.820 eV, vertical |

Table 5.2: First vertical ionisation energies (Eh, aug-cc-pVTZ) of Ne,
H₂O and NH₃ by each method, and the error against experiment (mEh).

``` r

ie_meth <- names(ie$Ne$IE)
mol_cols <- c(Ne = "#7570b3", H2O = "#2166ac", NH3 = "#1b9e77")
d <- ie_tab[ie_tab$method != "experiment", ]
d$method <- factor(d$method, levels = ie_meth)
plot_method_comparison(d, x = "method", y = "error_mEh", colour = "molecule", colors = mol_cols,
                       hover = "IE_Eh", ylab = "IE - IE(experiment) (mEh)",
                       reference = data.frame(value = c(1.6, -1.6), label = "", linetype = "dotted"))
```

Figure 5.1: First vertical ionisation energy of Ne, H₂O and NH₃
(aug-cc-pVTZ): error against experiment (mEh) by method. Dotted lines:
±1 kcal/mol (±1.6 mEh).

The pattern is the same for all three molecules. Koopmans’ theorem is
too high, ΔSCF too low, and the correlated methods close in on
experiment from the two sides. ΔMP2 already removes most of the error.
ΔCCSD(T) and EOM-IP-CCSD are within 3 mEh for the two molecules and
within 9 mEh for neon. The remaining differences are of the size of the
basis-set error and of the uncertainty of the experimental vertical
values.

### 5.3 Relaxation against correlation

The two corrections to Koopmans’ theorem can be separated: the
relaxation energy is $`E_\text{relax} = \text{IE}_\text{Koopmans} -
\text{IE}_\Delta\text{SCF}`$, and the correlation contribution
$`\Delta E_\text{corr} = \text{IE}_{\Delta\text{CCSD(T)}} - \text{IE}_\Delta\text{SCF}`$
([Table 5.3](#tbl-ie-decomposition)):

``` r

decomp <- t(sapply(ie, function(x) c(
  Koopmans_Eh   = x$IE[["Koopmans"]],
  relaxation_Eh = -(x$IE[["Koopmans"]] - x$IE[["ΔSCF"]]),
  correlation_Eh = x$IE[["ΔCCSD(T)"]] - x$IE[["ΔSCF"]],
  DCCSD_T_Eh    = x$IE[["ΔCCSD(T)"]])))
knitr::kable(cbind(decomp, experiment_Eh = ie_exp[rownames(decomp)]), digits = 4)
```

|     | Koopmans_Eh | relaxation_Eh | correlation_Eh | DCCSD_T_Eh | experiment_Eh |
|:----|------------:|--------------:|---------------:|-----------:|--------------:|
| Ne  |      0.8512 |       -0.1275 |         0.0649 |     0.7886 |        0.7925 |
| H2O |      0.5103 |       -0.1066 |         0.0623 |     0.4660 |        0.4638 |
| NH3 |      0.4295 |       -0.0845 |         0.0554 |     0.4004 |        0.3976 |

Table 5.3: Ionisation energy split into Koopmans’ value, orbital
relaxation (Koopmans − ΔSCF, with a minus sign) and correlation
(ΔCCSD(T) − ΔSCF), with ΔCCSD(T) and experiment (Eh).

Relaxation lowers the IE by 85 to 128 mEh and correlation raises it by
55 to 65 mEh. The cancellation is far from complete, so Koopmans’
theorem is still 32 to 59 mEh too high, but its error is smaller than
either correction on its own.

#### 5.3.1 What relaxation looks like

When an electron leaves the HOMO, the remaining electrons rearrange.
[Figure 5.2](#fig-ie-relaxation) shows this for water as a density
difference:

``` math
\delta\rho = \rho(\text{H}_2\text{O}^+) - \left[\rho(\text{H}_2\text{O}) - |\varphi_\text{HOMO}|^2\right] ,
```

the cation density (ΔSCF) minus the frozen-orbital cation of Koopmans’
theorem. Red is where the remaining electrons gather and blue where they
leave; δρ integrates to zero. The toggle shows the hole itself,
$`|\varphi_\text{HOMO}|^2`$ (the 1b₁ lone pair on oxygen):

``` r

neu   <- ie$H2O$neutral
mf_c  <- ie$H2O$cation
D_neu <- neu$make_rdm1()
D_cat <- mf_c$make_rdm1()                             # 2 x n x n: alpha and beta
D_cat <- D_cat[1, , ] + D_cat[2, , ]
homo  <- neu$mo_coeff[, orbital_index(neu, "HOMO")]
D_hole <- tcrossprod(homo)                            # |phi_HOMO|^2 as a density matrix
cube_relax <- density_cube(neu, dm = D_cat - (D_neu - D_hole), nx = 50, ny = 50, nz = 50)
cube_hole  <- density_cube(neu, dm = D_hole, nx = 50, ny = 50, nz = 50)
NGLVieweR_mole(neu) |>
  addCube(cube_relax, isolevel = 0.003, sign = "both", color = c("red", "blue"),
          name = "relaxation") |>
  addCube(cube_hole, isolevel = 0.01, sign = "positive", color = c("#e6ab02", "#e6ab02"),
          name = "HOMO hole") |>
  addVisibilityToggle("relaxation", names = "relaxation") |>
  addVisibilityToggle("HOMO hole", names = "HOMO hole", visible = FALSE)
```

Figure 5.2: Water, aug-cc-pVTZ: the relaxation of the other electrons
after ionisation, δρ (red: gain, blue: loss; isovalue ±0.003), and the
HOMO hole \|φ_HOMO\|² (toggle, isovalue 0.01).

Where the relaxation goes, atom by atom
([Table 5.4](#tbl-ie-relaxation-pop)):

``` r

D_relax <- D_cat - (D_neu - D_hole)
S <- neu$mol$intor("int1e_ovlp")
pop_ao <- rowSums(D_relax * S)                        # diag(D S), per AO
atom_of_ao <- sapply(strsplit(trimws(unlist(neu$mol$ao_labels())), " +"),
                     function(f) paste0(f[2], as.integer(f[1]) + 1))   # e.g. "O1", "H2"
pop_relax <- tapply(pop_ao, factor(atom_of_ao, levels = unique(atom_of_ao)), sum)
knitr::kable(data.frame(atom = names(pop_relax), population = as.vector(pop_relax)),
             digits = c(0, 3), col.names = c("atom", "δρ population (e)"))
```

| atom | δρ population (e) |
|:-----|------------------:|
| O1   |             0.252 |
| H2   |            -0.126 |
| H3   |            -0.126 |

Table 5.4: Water: Mulliken populations of the relaxation density δρ by
atom (electrons; positive = gained).

The remaining electrons move towards oxygen, the atom that lost the
electron, to screen the positive hole; the hydrogen atoms give up
density. This rearrangement, missing from the frozen orbitals of
Koopmans’ theorem, is what lowers the cation energy by the relaxation
energy.

### 5.4 More than one ionisation: the water photoelectron spectrum

Koopmans’ theorem gives an IE for every occupied orbital, and
EOM-IP-CCSD gives several ionised states at once. Water’s photoelectron
spectrum has three valence bands, from the 1b₁, 3a₁ and 1b₂ orbitals
(experimental vertical values 12.62, 14.74 and 18.51 eV).
[Table 5.5](#tbl-water-pes) gives the three ionisation energies and
[Figure 5.3](#fig-water-pes) draws them:

``` r

pes_exp_eV <- c(12.62, 14.74, 18.51)
pes <- data.frame(state = rep(c("1b1", "3a1", "1b2"), 3),
                  method = rep(c("Koopmans", "EOM-IP-CCSD", "experiment"), each = 3),
                  IE_Eh = c(ie$H2O$koopmans3, ie$H2O$eom3, pes_exp_eV / hartree_eV))
pes$x <- match(pes$method, unique(pes$method))
knitr::kable(reshape(pes[, 1:3], idvar = "state", timevar = "method", direction = "wide"),
             digits = 4, row.names = FALSE,
             col.names = c("band", "Koopmans", "EOM-IP-CCSD", "experiment"))
```

| band | Koopmans | EOM-IP-CCSD | experiment |
|:-----|---------:|------------:|-----------:|
| 1b1  |   0.5103 |      0.4630 |     0.4638 |
| 3a1  |   0.5849 |      0.5447 |     0.5417 |
| 1b2  |   0.7175 |      0.6981 |     0.6802 |

Table 5.5: Water: the three lowest vertical ionisation energies (Eh)
from Koopmans’ theorem, EOM-IP-CCSD (aug-cc-pVTZ) and experiment.

``` r

state_cols <- c("1b1" = "#2166ac", "3a1" = "#1b9e77", "1b2" = "#d95f02")
p <- plot_ly()
for (st in names(state_cols)) {
  ds <- pes[pes$state == st, ]
  for (k in seq_len(nrow(ds))) {
    p <- add_trace(p, x = ds$x[k] + c(-0.3, 0.3), y = rep(ds$IE_Eh[k], 2), type = "scatter",
                   mode = "lines", line = list(color = state_cols[[st]], width = 4),
                   name = st, legendgroup = st, showlegend = (k == 1),
                   text = sprintf("%s, %s: %.4f Eh", st, ds$method[k], ds$IE_Eh[k]),
                   hoverinfo = "text")
  }
}
p |> layout(xaxis = list(tickvals = 1:3, ticktext = unique(pes$method), title = "",
                         range = c(0.4, 3.6)),
            yaxis = list(title = "vertical IE (Eh)"))
```

Figure 5.3: Water: the three lowest vertical ionisation energies from
Koopmans’ theorem, EOM-IP-CCSD and experiment, as level diagrams.

Koopmans’ theorem keeps the order of the bands but puts each too high.
EOM-IP-CCSD brings the first two within 3 mEh of experiment; the third
(1b₂, a broad band with strong vibrational structure) is still 18 mEh
too high.

**Summary of the example.** For Ne, H₂O and NH₃, Koopmans’ theorem puts
the first ionisation energy 32–59 mEh too high and ΔSCF 53–69 mEh too
low; ΔCCSD(T) and EOM-IP-CCSD come within a few mEh of experiment
([Table 5.2](#tbl-ie), [Figure 5.1](#fig-ie)). Orbital relaxation lowers
the ionisation energy by 85–128 mEh and correlation raises it by 55–65
mEh, so the two partly cancel in Koopmans’ theorem
([Table 5.3](#tbl-ie-decomposition)). In water the relaxation moves 0.25
e towards oxygen ([Figure 5.2](#fig-ie-relaxation),
[Table 5.4](#tbl-ie-relaxation-pop)), and EOM-IP-CCSD reproduces the
first two photoelectron bands within a few mEh
([Table 5.5](#tbl-water-pes), [Figure 5.3](#fig-water-pes)).

## 6 Natural orbitals and multireference character

### 6.1 Occupation numbers measure how far from one determinant we are

Any wavefunction defines a one-electron density matrix $`\gamma`$. Its
eigenvectors are the **natural orbitals**, and its eigenvalues the
**natural occupation numbers** $`n_i`$, between 0 and 2, which add up to
the number of electrons:

``` math
\gamma\, \mathbf{u}_i = n_i\, \mathbf{u}_i , \qquad \sum_i n_i = N .
```

For one determinant such as HF, every occupation is exactly 2 or 0. A
correlated wavefunction has fractional occupations, and *how* fractional
tells what kind of correlation it is:

- **Dynamic correlation**: all occupations stay close to 2 or 0 (for
  example 1.97 and 0.02). The electrons avoid each other at short range;
  HF is a good starting point, and MP2 or CCSD(T) fix the rest (Sections
  [1](#sec-he-lif)–[5](#sec-ionisation)).
- **Static (non-dynamic) correlation**: some occupations move far from 2
  and 0, towards 1 and 1. Two or more determinants matter about equally,
  and no single determinant is a good starting point. This is
  **multireference character**; the H₂ dissociation of Section
  [2](#sec-h2-dissociation) was the simplest case.

**CASSCF** (complete active space SCF) is built for this case. A few
*active* orbitals hold a few *active* electrons, CAS(*n*,*m*) for *n*
electrons in *m* orbitals. Within the active space the wavefunction is a
full CI, and the orbitals themselves are optimised at the same time. The
other orbitals stay doubly occupied (core) or empty. CASSCF describes
static correlation well, but it misses most of the dynamic correlation
outside the active space.

LiH shows both kinds of correlation. Near equilibrium the bond is ionic
(about Li⁺H⁻), and HF works well. The neutral atoms Li + H lie lower
than the ions Li⁺ + H⁻ at large distance, so the wavefunction changes
from ionic to covalent as the bond is stretched, and at dissociation the
two bond electrons sit on different atoms, like the H₂ pair of Section
[2](#sec-h2-dissociation). The active space CAS(2,2) is the bonding σ
orbital and its antibonding partner σ\*; the Li 1s pair stays in the
core.

### 6.2 The scan

`lih_point()` runs RHF, FCI and CASSCF(2,2) at one distance (cc-pVDZ, 19
functions; FCI for four electrons is cheap). It returns the energies,
the four largest FCI natural occupations, the CASSCF active occupations,
the weight of the HF determinant in the FCI wavefunction, and the dipole
moment from the FCI density. The CASSCF active orbitals are picked by
symmetry (two σ orbitals, irrep A1 in PySCF’s C_(2v) subgroup), and each
point starts from the CASSCF orbitals of the previous one, so the active
space follows the same two orbitals along the curve:

``` r

mcscf_mod <- pyscf_import("mcscf")
lih_point <- function(R, guess = NULL) {
  mol <- gto_M(atom = sprintf("Li 0 0 0; H 0 0 %.4f", R), basis = "cc-pvdz",
               symmetry = TRUE, verbose = 0)
  mf <- scf_RHF(mol); mf$conv_tol <- 1e-10; mf$kernel()
  # FCI: energy, CI vector, one-electron density matrix in the MO basis
  myfci <- fci_FCI(mf)
  res <- myfci$kernel()
  g_mo <- myfci$make_rdm1(res[[2]], mol$nao, mol$nelectron)
  no <- eigen(g_mo, symmetric = TRUE)                  # natural orbitals (MO basis)
  D_ao <- mf$mo_coeff %*% g_mo %*% t(mf$mo_coeff)
  mu <- mf$dip_moment(mol, D_ao, verbose = 0L)          # Debye
  # CASSCF(2,2): two active sigma (A1) orbitals, one doubly occupied A1 core
  mc <- mcscf_CASSCF(mf, 2L, 2L)
  mo0 <- if (is.null(guess)) mcscf_mod$sort_mo_by_irrep(mc, mf$mo_coeff, list(A1 = 2L), list(A1 = 1L))
         else mcscf_mod$project_init_guess(mc, guess)
  mc$kernel(mo0)
  n_cas <- eigen(mc$fcisolver$make_rdm1(mc$ci, 2L, c(1L, 1L)), symmetric = TRUE)$values
  list(row = data.frame(R = R, RHF = mf$e_tot, CASSCF = mc$e_tot, FCI = res[[1]],
                        n1 = no$values[1], n2 = no$values[2], n3 = no$values[3], n4 = no$values[4],
                        cas_n1 = n_cas[1], cas_n2 = n_cas[2],
                        c0_sq = res[[2]][1, 1]^2,
                        dipole_FCI = abs(mu[[3]]),
                        dipole_RHF = abs(mf$dip_moment(verbose = 0L)[[3]])),
       mc_mo = mc$mo_coeff, mf = mf, no_ao = mf$mo_coeff %*% no$vectors, n = no$values)
}
```

``` r

R_lih <- round(seq(1.0, 6.0, by = 0.1), 2)
t_lih <- system.time({
  lih_pts <- vector("list", length(R_lih)); guess <- NULL
  for (k in seq_along(R_lih)) {
    lih_pts[[k]] <- lih_point(R_lih[k], guess)
    guess <- lih_pts[[k]]$mc_mo
  }
})[["elapsed"]]
lih <- do.call(rbind, lapply(lih_pts, `[[`, "row"))

# Separated atoms in the same basis: Li (doublet, FCI) and H (one electron)
mol_Li <- gto_M(atom = "Li 0 0 0", basis = "cc-pvdz", spin = 1L, verbose = 0)
mf_Li <- scf_ROHF(mol_Li); invisible(mf_Li$kernel())
E_Li <- fci_FCI(mf_Li)$kernel()[[1]]
mol_H6 <- gto_M(atom = "H 0 0 0", basis = "cc-pvdz", spin = 1L, verbose = 0)
E_H6 <- scf_UHF(mol_H6)$kernel()
c(points = nrow(lih), seconds = t_lih, E_Li_plus_E_H = E_Li + E_H6)
```

           points       seconds E_Li_plus_E_H
        51.000000     21.344000     -7.931916 

### 6.3 Energies

The three potential energy curves are in [Figure 6.1](#fig-lih-energy),
and the bond lengths and well depths in
[Table 6.1](#tbl-lih-spectroscopic).

``` r

cols6 <- c(RHF = "#7f7f7f", CASSCF = "#d95f02", FCI = "#2166ac")
plot_scan(lih, methods = names(cols6), reference = "FCI", limits = c("Li + H" = E_Li + E_H6),
          colors = cols6, xlab = "Li-H distance R (Å)")
```

Figure 6.1: LiH, cc-pVDZ. Top: RHF, CASSCF(2,2) and FCI potential energy
curves, with the energy of the separated atoms (dotted). Bottom: error
against FCI.

``` r

lih_min <- function(m) {
  k <- diatomic_constants(lih$R, lih[[m]], E_inf = E_Li + E_H6)
  c(k[c("R_e", "D_e")], E_6A_minus_atoms_mEh = 1000 * (lih[[m]][lih$R == 6] - (E_Li + E_H6)))
}
spec6 <- data.frame(method = names(cols6), t(sapply(names(cols6), lih_min)), row.names = NULL)
spec6 <- rbind(spec6, data.frame(method = "experiment", R_e = 1.5949, D_e = 2.515 / hartree_eV,
                                 E_6A_minus_atoms_mEh = NA))
knitr::kable(spec6, digits = c(0, 4, 4, 2))
```

| method     |    R_e |    D_e | E_6A_minus_atoms_mEh |
|:-----------|-------:|-------:|---------------------:|
| RHF        | 1.6191 | 0.0518 |               117.06 |
| CASSCF     | 1.6476 | 0.0685 |                 0.23 |
| FCI        | 1.6155 | 0.0829 |                -0.08 |
| experiment | 1.5949 | 0.0924 |                   NA |

Table 6.1: LiH, cc-pVDZ: equilibrium bond length R_(e) (Å) and well
depth D_(e) (Eh) from a spline through the scan, and the energy at 6 Å
relative to the separated atoms (mEh); experiment in the last row.

The experimental well depth is 0.0924 Eh (2.515 eV). RHF does well at
the bottom of the well but goes to far too high an energy at large
distance, as in H₂. CASSCF(2,2) has the right shape: its error against
FCI is 14.6 mEh at 1.6 Å but only 0.30 mEh at 6 Å. Near equilibrium the
missing correlation is dynamic (outside the two active orbitals); at
long range almost all of it is the static correlation of the stretched
pair, which CAS(2,2) describes completely.

### 6.4 Natural occupations along the bond

[Figure 6.2](#fig-lih-occupations) follows the natural occupation
numbers along the curve.

``` r

occ_series <- c(n1 = "FCI n1 (Li 1s)", n2 = "FCI n2 (σ)", n3 = "FCI n3 (σ*)", n4 = "FCI n4",
                cas_n1 = "CASSCF σ", cas_n2 = "CASSCF σ*", c0_sq = "c₀² (HF determinant)")
occ <- do.call(rbind, lapply(names(occ_series), function(k)
  data.frame(R = lih$R, value = lih[[k]], series = occ_series[[k]])))
occ$series <- factor(occ$series, levels = occ_series)
plot_method_comparison(occ, x = "R", y = "value", colour = "series",
                       lines = occ_series[c("n1", "n2", "n3", "n4", "c0_sq")], point_size = 1.5,
                       colors = setNames(c("#7f7f7f", "#2166ac", "#d95f02", "#1b9e77",
                                           "#2166ac", "#d95f02", "black"), occ_series),
                       linetypes = setNames(c("solid", "solid", "solid", "solid", "solid", "solid",
                                              "dashed"), occ_series),
                       xlab = "Li-H distance R (Å)", ylab = "occupation number / weight")
```

Figure 6.2: LiH: natural occupation numbers of the FCI wavefunction
(lines) and of CASSCF(2,2) (dots), and the weight c₀² of the HF
determinant in the FCI wavefunction.

Near equilibrium the occupations are close to 2 and 0, with the bond
pair at 1.948 and its antibonding partner at 0.032: one determinant is a
good description, and the correlation is dynamic. Beyond about 3 Å the
two occupations move together quickly, and at 6 Å they are 1.045 and
0.955, one electron in each: two determinants are now equally important.
The HF determinant keeps only 37 % of the FCI wavefunction. This weight
depends on the orbitals used, and the RHF orbitals are poor at long
range, so the occupation numbers, which do not depend on any choice of
orbitals, are the better measure. The Li 1s pair (n1) stays at 2
throughout, which is why it can stay in the CASSCF core. CASSCF(2,2)
follows the FCI σ and σ\* occupations closely.

### 6.5 From ionic to covalent: the dipole moment

The change of character shows directly in the dipole moment. An ionic
Li⁺H⁻ pair has a dipole that grows with distance, and two neutral atoms
have none ([Figure 6.3](#fig-lih-dipole)):

``` r

dip <- rbind(data.frame(R = lih$R, value = lih$dipole_FCI, method = "FCI"),
             data.frame(R = lih$R, value = lih$dipole_RHF, method = "RHF"))
plot_method_comparison(dip, x = "R", y = "value", colour = "method",
                       colors = c(FCI = "#2166ac", RHF = "#7f7f7f"), point_size = 0,
                       marks = data.frame(x = 1.5949, y = 5.88, label = "experiment"),
                       xlab = "Li-H distance R (Å)", ylab = "|dipole| (D)")
```

Figure 6.3: LiH, cc-pVDZ: dipole moment from the FCI and RHF densities
along the bond. Cross: experimental value at the equilibrium distance.

At 1.6 Å the FCI dipole is 5.72 D (experiment 5.88 D). It grows up to
about 2.5 Å, where the electron starts to move back to lithium, and then
drops to zero: the ionic bond has turned into two neutral atoms. RHF
keeps the ionic character and its dipole keeps growing, which is the
same failure as its energy at long range.

### 6.6 The natural orbitals in 3D

At 4 Å, in the middle of the change, the two FCI natural orbitals σ and
σ\* have occupations 1.38 and 0.62. Their sum and difference put one
electron on each atom, like the UHF orbitals of H₂ on the [HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#sec-uhf)
([Figure 6.4](#fig-lih-no)):

``` r

pt4 <- lih_pts[[which(R_lih == 4)]]
NGLVieweR_mole(pt4$mf) |>
  addOrbital(pt4$mf, 2, mo_coeff = pt4$no_ao, isolevel = 0.03, nx = 50, ny = 50, nz = 50,
             name = "sigma") |>
  addOrbital(pt4$mf, 3, mo_coeff = pt4$no_ao, isolevel = 0.03, nx = 50, ny = 50, nz = 50,
             name = "sigma*", color = c("#1b9e77", "#d95f02")) |>
  addVisibilityToggle(sprintf("σ (n = %.2f)", pt4$n[2]), names = "sigma") |>
  addVisibilityToggle(sprintf("σ* (n = %.2f)", pt4$n[3]), names = "sigma*", visible = FALSE)
```

Figure 6.4: LiH at 4 Å, cc-pVDZ (Li left, H right): the FCI natural
orbitals σ (bonding) and σ\* (antibonding), isovalue 0.03, with their
occupations on the buttons. Use the buttons to switch.

**Summary of the example.** Near its equilibrium distance LiH is a
single-determinant molecule: the FCI occupations of σ and σ\* are 1.948
and 0.032 at 1.6 Å, and RHF gives a good bond length
([Table 6.1](#tbl-lih-spectroscopic)). Stretching the bond moves the two
occupations to 1.045 and 0.955 at 6 Å
([Figure 6.2](#fig-lih-occupations)): two determinants matter equally,
RHF ends 117 mEh above the separated atoms, and CASSCF(2,2), whose error
against FCI falls from 14.6 to 0.30 mEh, describes the static
correlation ([Figure 6.1](#fig-lih-energy)). The FCI dipole shows the
change from ionic to covalent: it peaks near 2.5 Å and falls to zero,
while the RHF dipole keeps growing ([Figure 6.3](#fig-lih-dipole)); the
natural orbitals at 4 Å are in [Figure 6.4](#fig-lih-no).

## 7 Excited states of formaldehyde

### 7.1 Three ways to excite a molecule

Formaldehyde, H₂C=O, is the simplest carbonyl compound and the standard
test case for excited states. Its highest occupied orbital is a
non-bonding lone pair on oxygen (**n**), below it lies the C=O **π**
orbital, and the lowest empty valence orbital is **π\***. The classic
transitions are n→π\* (the weak near-UV band of aldehydes and ketones)
and π→π\*, plus **Rydberg** states, in which an electron goes into a
large, diffuse orbital (3s, 3p, …) around the whole molecule, like an
electron of an excited atom.

The methods, from the simplest:

- **CIS** (configuration interaction with singles): the excited state is
  a linear combination of all singly excited determinants $`\Phi_i^a`$,
  with coefficients from the eigenvalue problem $`\mathbf{A}\mathbf{X} =
  \omega\mathbf{X}`$, where
  $`A_{ia,jb} = (\varepsilon_a - \varepsilon_i)\delta_{ij}\delta_{ab} +
  \langle\text{coupling}\rangle`$. It is the excited-state analogue of
  HF and has no correlation. In PySCF it is the Tamm-Dancoff
  approximation (`TDA`) applied to HF.
- **TDHF** (time-dependent HF, also called RPA) adds de-excitations,
  ``` math
  \begin{pmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{B} & \mathbf{A} \end{pmatrix}
  \begin{pmatrix} \mathbf{X} \\ \mathbf{Y} \end{pmatrix}
  = \omega \begin{pmatrix} \mathbf{1} & \mathbf{0} \\ \mathbf{0} & \mathbf{-1} \end{pmatrix}
  \begin{pmatrix} \mathbf{X} \\ \mathbf{Y} \end{pmatrix} ,
  ```
  which describes the linear response of the HF ground state to light.
- **EOM-EE-CCSD** (equation-of-motion CCSD for excitation energies)
  finds excited states as eigenstates of the CCSD similarity-transformed
  Hamiltonian $`e^{-T}He^{T}`$ in the space of single and double
  excitations. It includes correlation in both the ground and the
  excited states and is usually within about 0.1-0.3 eV (4-10 mEh) for
  states of single-excitation character.

The intensity of a transition is its **oscillator strength**
$`f = \tfrac{2}{3}\,\omega\,|\langle 0|\hat{\boldsymbol\mu}|n\rangle|^2`$.
In the C_(2v) point group of formaldehyde the dipole operator has
components of symmetry A₁ (*z*, along C=O), B₁ (*x*, out of plane) and
B₂ (*y*, in plane), so transitions to A₂ states are **forbidden**
($`f = 0`$). With the molecule in the *yz* plane, n has b₂ and π and π\*
have b₁ symmetry, so n→π\* is b₂ × b₁ = A₂: it is dark.

``` r

# Formaldehyde, experimental geometry: C=O 1.205 Å, C-H 1.101 Å, H-C-H 116.3°,
# molecule in the yz plane with C=O along z
h2co <- local({
  hch <- 116.3 * pi / 180
  y <- 1.101 * sin(hch / 2); z <- -1.101 * cos(hch / 2)
  sprintf("C 0 0 0; O 0 0 1.205; H 0 %.6f %.6f; H 0 %.6f %.6f", y, z, -y, z)
})
# Approximate experimental vertical excitation energies (eV, literature)
h2co_exp_eV <- c("1A2 n→π*" = 4.07, "1B2 n→3s" = 7.09, "3A2 n→π*" = 3.50)
```

### 7.2 Labelling the states

Each state is named by its symmetry and by its character. The symmetry
is the product of the symmetries of the orbitals of the dominant
excitation $`i \to a`$ (the largest coefficient in $`\mathbf X`$ for CIS
and TDHF, in the singles part $`r_1`$ for EOM-CCSD); PySCF numbers the
C_(2v) irreps so that this product is a bitwise XOR of their ids. The
occupied orbital gets a chemical name: n (the HOMO), π (the occupied b₁
orbital) or σ.

Naming the *virtual* side needs care. With diffuse functions the HF
virtual orbitals are no longer clean: in aug-cc-pVDZ the valence π\*
orbital is spread over two canonical virtuals, mixed with diffuse 3p
functions. A better measure is the **valence weight** of the excited
electron: the share of it that lies in the span of a minimal basis of
atomic valence orbitals (PySCF’s MINAO basis: 1s on H; 1s, 2s and 2p on
C and O). Compact valence orbitals such as π\* have most of their weight
there, diffuse Rydberg orbitals almost none (below 0.15 here). A weight
above 0.3 means a valence excitation (π\* if the excited orbital has b₁
symmetry, σ\* otherwise); a smaller one means a Rydberg state.

``` r

symm <- pyscf_import("symm")
eom_mod <- pyscf_import("cc.eom_rccsd")

orbital_names <- function(mf) {
  mol <- mf$mol
  irr <- unlist(symm$label_orb_symm(mol, mol$irrep_name, mol$symm_orb, mf$mo_coeff))
  C <- mf$mo_coeff; nocc <- sum(mf$mo_occ > 0)
  r1 <- mol$intor("int1e_r"); r2 <- mol$intor("int1e_r2")      # <r_k> (3 x n x n) and <r^2>
  spread <- sapply(seq_len(ncol(C)), function(k) {
    ck <- C[, k]
    m <- sapply(1:3, function(q) sum(ck * (r1[q, , ] %*% ck)))
    sum(ck * (r2 %*% ck)) - sum(m^2)                           # <r^2> - |<r>|^2, bohr^2
  })
  name <- rep("σ", nocc)
  occ <- seq_len(nocc)
  name[occ[irr[occ] == "B1"]] <- "π"                          # occupied b1: the C=O pi orbital
  name[nocc] <- "n"                                           # HOMO: oxygen lone pair (b2)
  data.frame(orbital = seq_len(ncol(C)), irrep = irr,
             name = c(name, rep("", ncol(C) - nocc)),
             energy_Eh = mf$mo_energy, spread_bohr2 = spread)
}

# Projector onto the minimal valence basis (MINAO), in the virtual MO basis:
# W[a, b] = <a| P_minao |b>, so that x W x^T is the valence weight of x
valence_projector <- function(mf) {
  mol <- mf$mol
  xyz <- mol$atom_coords()                                  # bohr, as PySCF oriented it
  sym <- sapply(seq_len(mol$natm) - 1L, function(k) mol$atom_symbol(k))
  real <- sapply(seq_len(mol$natm) - 1L, function(k) mol$atom_charge(k)) > 0   # skip ghost atoms
  xyz <- xyz[real, , drop = FALSE]; sym <- sym[real]
  mol_min <- gto_M(atom = paste(sprintf("%s %.10f %.10f %.10f", sym, xyz[, 1], xyz[, 2], xyz[, 3]),
                                collapse = "; "),
                   unit = "Bohr", basis = "minao", verbose = 0)
  Sx <- pyscf_import("gto")$intor_cross("int1e_ovlp", mol, mol_min)
  Cv <- mf$mo_coeff[, mf$mo_occ == 0]
  P  <- Sx %*% solve(mol_min$intor("int1e_ovlp"), t(Sx))
  t(Cv) %*% P %*% Cv
}

label_state <- function(x, orb, mol, nocc, W) {        # x: nocc x nvir amplitudes
  k <- which(abs(x) == max(abs(x)), arr.ind = TRUE)[1, ]
  i <- k[[1]]; a <- nocc + k[[2]]
  ids <- unlist(mol$irrep_id); names(ids) <- unlist(mol$irrep_name)
  sym <- symm$irrep_id2name("C2v", bitwXor(ids[[orb$irrep[i]]], ids[[orb$irrep[a]]]))
  w_val <- sum((x %*% W) * x) / sum(x^2)                # valence weight of the excited electron
  particle <- if (w_val < 0.3) "Ryd" else if (orb$irrep[a] == "B1") "π*" else "σ*"
  c(symmetry = sym, character = sprintf("%s→%s", orb$name[i], particle),
    excitation = sprintf("%d→%d", i, a), valence_weight = sprintf("%.2f", w_val))
}
```

`h2co_states()` runs CIS and TDHF (singlets with oscillator strengths,
and triplets) and EOM-CCSD (singlets and triplets) in one basis, and
returns one table:

``` r

h2co_states <- function(basis, n_singlet = 10L, n_triplet = 6L) {
  mol <- gto_M(atom = h2co, basis = basis, symmetry = TRUE, verbose = 0)
  mf <- scf_RHF(mol); mf$conv_tol <- 1e-10; mf$kernel()
  orb <- orbital_names(mf); nocc <- sum(mf$mo_occ > 0)
  W <- valence_projector(mf)
  rows <- list(); keep <- list()
  for (method in c("CIS", "TDHF")) for (spin in c("singlet", "triplet")) {
    td <- if (method == "CIS") mf$TDA() else mf$TDHF()
    td$singlet <- spin == "singlet"
    td$nstates <- if (spin == "singlet") n_singlet else n_triplet
    td$kernel()
    f <- if (spin == "singlet") as.vector(td$oscillator_strength()) else rep(0, length(td$e))
    lab <- t(sapply(seq_along(td$e), function(k) label_state(td$xy[[k]][[1]], orb, mol, nocc, W)))
    rows[[length(rows) + 1]] <- data.frame(basis, method, spin, state = seq_along(td$e), lab,
                                           energy_Eh = as.vector(td$e), f = f)
    keep[[paste(method, spin)]] <- td
  }
  mycc <- cc_CCSD(mf); mycc$kernel()
  for (spin in c("singlet", "triplet")) {
    eom <- if (spin == "singlet") eom_mod$EOMEESinglet(mycc) else eom_mod$EOMEETriplet(mycc)
    res <- eom$kernel(nroots = if (spin == "singlet") n_singlet else n_triplet)
    e <- as.vector(res[[1]]); v <- res[[2]]
    if (is.matrix(v)) v <- lapply(seq_len(nrow(v)), function(k) v[k, ])   # one vector per state
    lab <- t(sapply(seq_along(e), function(k)
      label_state(eom$vector_to_amplitudes(v[[k]])[[1]], orb, mol, nocc, W)))
    rows[[length(rows) + 1]] <- data.frame(basis, method = "EOM-CCSD", spin, state = seq_along(e),
                                           lab, energy_Eh = e, f = NA)
  }
  list(states = do.call(rbind, rows), orbitals = orb, mf = mf, td = keep)
}
t_h2co <- system.time({
  ex_dz  <- h2co_states("cc-pvdz")
  ex_adz <- h2co_states("aug-cc-pvdz")
})[["elapsed"]]
c(seconds = t_h2co)
```

    seconds
     59.494 

``` r

knitr::kable(ex_dz$orbitals[6:12, ], digits = c(0, 0, 0, 4, 1), row.names = FALSE,
             col.names = c("orbital", "symmetry", "name", "energy (Eh)", "spread (bohr²)"))
```

| orbital | symmetry | name | energy (Eh) | spread (bohr²) |
|--------:|:---------|:-----|------------:|---------------:|
|       6 | A1       | σ    |     -0.6461 |            4.2 |
|       7 | B1       | π    |     -0.5291 |            3.5 |
|       8 | B2       | n    |     -0.4357 |            5.6 |
|       9 | B1       |      |      0.1360 |            6.1 |
|      10 | A1       |      |      0.1897 |           14.1 |
|      11 | B2       |      |      0.2575 |           14.8 |
|      12 | A1       |      |      0.3604 |           10.4 |

Table 7.1: Formaldehyde, RHF/cc-pVDZ: orbitals 6–12 with their C_(2v)
symmetry, chemical name (occupied orbitals), energy and spatial extent
⟨r²⟩ − \|⟨r⟩\|².

In cc-pVDZ ([Table 7.1](#tbl-h2co-orbitals)), orbital 7 is π (b₁), 8 is
n (b₂, the HOMO) and 9 is the LUMO π\* (b₁), all compact (spreads of a
few bohr²). In aug-cc-pVDZ the lowest virtuals are diffuse (spreads of
20-60 bohr²) and π\* is mixed into two of them, which is why the valence
weight is used for naming.

### 7.3 The orbitals and the n→π\* excitation

[Figure 7.1](#fig-h2co-view) shows n, π and π\* in cc-pVDZ, and two
densities of the lowest singlet state (CIS, n→π\*). The **difference
density** (excited minus ground state) shows where the electron comes
from (blue) and where it goes (red). The **transition density**
$`\varphi_n\varphi_{\pi^*}`$ is the quantity whose dipole moment gives
the transition dipole: it is antisymmetric under both mirror planes, so
its dipole vanishes and the transition is dark.

``` r

mf_f  <- ex_dz$mf
cis_f <- ex_dz$td[["CIS singlet"]]
NGLVieweR_mole(mf_f) |>
  addOrbital(mf_f, 8, isolevel = 0.06, nx = 40, ny = 40, nz = 40, name = "n") |>
  addOrbital(mf_f, 7, isolevel = 0.06, nx = 40, ny = 40, nz = 40, name = "pi",
             color = c("#1b9e77", "#d95f02")) |>
  addOrbital(mf_f, 9, isolevel = 0.06, nx = 40, ny = 40, nz = 40, name = "pi*",
             color = c("#7570b3", "#e6ab02")) |>
  addExcitationDensity(cis_f, state = 1, type = "difference", isolevel = 0.004,
                       color = c("red", "blue"), nx = 40, ny = 40, nz = 40, name = "difference") |>
  addExcitationDensity(cis_f, state = 1, type = "transition", isolevel = 0.004,
                       color = c("#2166ac", "#b2182b"), nx = 40, ny = 40, nz = 40, name = "transition") |>
  addVisibilityToggle("n", names = "n") |>
  addVisibilityToggle("π", names = "pi", visible = FALSE) |>
  addVisibilityToggle("π*", names = "pi*", visible = FALSE) |>
  addVisibilityToggle("Δρ n→π*", names = "difference", visible = FALSE) |>
  addVisibilityToggle("transition density", names = "transition", visible = FALSE)
```

Figure 7.1: Formaldehyde, cc-pVDZ: the orbitals n, π and π\* (isovalue
0.06), and the CIS difference density and transition density of the
n→π\* state (isovalue 0.004). Use the buttons to switch.

The difference density takes electron density out of the in-plane oxygen
lone pair and puts it into the out-of-plane π\* orbital, which has more
weight on carbon: the n→π\* state is less polar than the ground state.

### 7.4 The states

The ten lowest singlet states in aug-cc-pVDZ from EOM-CCSD
([Table 7.2](#tbl-h2co-eom)) and from TDHF, with oscillator strengths
([Table 7.3](#tbl-h2co-tdhf)):

``` r

st <- ex_adz$states
show <- function(meth, sp) {
  d <- st[st$method == meth & st$spin == sp,
          c("state", "symmetry", "character", "excitation", "valence_weight", "energy_Eh", "f")]
  if (meth == "EOM-CCSD") d$f <- NULL
  d
}
```

``` r

knitr::kable(show("EOM-CCSD", "singlet"), digits = 4, row.names = FALSE)
```

| state | symmetry | character | excitation | valence_weight | energy_Eh |
|------:|:---------|:----------|:-----------|:---------------|----------:|
|     1 | A2       | n→π\*     | 8→11       | 0.95           |    0.1485 |
|     2 | B2       | n→Ryd     | 8→9        | 0.25           |    0.2587 |
|     3 | B2       | n→Ryd     | 8→12       | 0.16           |    0.2937 |
|     4 | A1       | n→Ryd     | 8→10       | 0.11           |    0.2958 |
|     5 | A2       | n→Ryd     | 8→13       | 0.01           |    0.3165 |
|     6 | A1       | π→π\*     | 7→11       | 0.70           |    0.3598 |
|     7 | B2       | n→Ryd     | 8→15       | 0.17           |    0.3795 |
|     8 | A1       | n→Ryd     | 8→14       | 0.14           |    0.3840 |
|     9 | A2       | σ→π\*     | 5→11       | 0.94           |    0.3890 |
|    10 | B2       | n→Ryd     | 8→16       | 0.11           |    0.3932 |

Table 7.2: Formaldehyde, EOM-CCSD singlet states in aug-cc-pVDZ:
symmetry, character, dominant excitation, valence weight of the excited
electron and excitation energy (Eh).

``` r

knitr::kable(show("TDHF", "singlet"), digits = 4, row.names = FALSE)
```

| state | symmetry | character | excitation | valence_weight | energy_Eh |      f |
|------:|:---------|:----------|:-----------|:---------------|----------:|-------:|
|     1 | A2       | n→π\*     | 8→11       | 0.96           |    0.1617 | 0.0000 |
|     2 | B2       | n→Ryd     | 8→9        | 0.23           |    0.3141 | 0.0262 |
|     3 | A1       | π→π\*     | 7→11       | 0.83           |    0.3422 | 0.2242 |
|     4 | B2       | n→Ryd     | 8→12       | 0.17           |    0.3459 | 0.0489 |
|     5 | A1       | n→Ryd     | 8→10       | 0.13           |    0.3523 | 0.0288 |
|     6 | B1       | σ→π\*     | 6→11       | 0.97           |    0.3559 | 0.0000 |
|     7 | A2       | n→Ryd     | 8→13       | 0.02           |    0.3738 | 0.0000 |
|     8 | A2       | σ→π\*     | 5→11       | 0.87           |    0.4120 | 0.0000 |
|     9 | B1       | π→Ryd     | 7→9        | 0.21           |    0.4127 | 0.0643 |
|    10 | A1       | n→Ryd     | 8→14       | 0.03           |    0.4347 | 0.0004 |

Table 7.3: Formaldehyde, TDHF singlet states in aug-cc-pVDZ, with
oscillator strengths f.

The lowest singlet is the dark 1A₂ n→π\* state in every method. Above it
come several n→Rydberg states, and the valence π→π\* state lies higher,
mixed with Rydberg states (its character in the table depends on the
method). [Table 7.4](#tbl-h2co-selected) picks the states that can be
compared with experiment, plus the π→π\* states:

``` r

pick <- function(d, meth, sp, sym, char) {
  x <- d[d$method == meth & d$spin == sp & d$symmetry == sym & grepl(char, d$character, fixed = TRUE), ]
  if (nrow(x)) x$energy_Eh[1] else NA
}
targets <- data.frame(state = c("1A2 n→π*", "1B2 n→3s", "1A1 π→π*", "3A2 n→π*", "3A1 π→π*"),
                      spin = c("singlet", "singlet", "singlet", "triplet", "triplet"),
                      sym  = c("A2", "B2", "A1", "A2", "A1"),
                      char = c("n→π*", "n→Ryd", "π→π*", "n→π*", "π→π*"))
sel <- function(d) sapply(c("CIS", "TDHF", "EOM-CCSD"), function(m)
  mapply(function(sp, sy, ch) pick(d, m, sp, sy, ch), targets$spin, targets$sym, targets$char))
sel_adz <- sel(ex_adz$states)
sel_dz  <- sel(ex_dz$states)
tab7 <- data.frame(state = targets$state, sel_adz,
                   EOM_CCSD_ccpVDZ = sel_dz[, "EOM-CCSD"], check.names = FALSE)
tab7$experiment_Eh <- h2co_exp_eV[tab7$state] / hartree_eV
tab7$experiment <- ifelse(is.na(h2co_exp_eV[tab7$state]), "",
                          sprintf("%.2f eV", h2co_exp_eV[tab7$state]))
knitr::kable(tab7, digits = 4, row.names = FALSE)
```

| state     |    CIS |   TDHF | EOM-CCSD | EOM_CCSD_ccpVDZ | experiment_Eh | experiment |
|:----------|-------:|-------:|---------:|----------------:|--------------:|:-----------|
| 1A2 n→π\* | 0.1680 | 0.1617 |   0.1485 |          0.1515 |        0.1496 | 4.07 eV    |
| 1B2 n→3s  | 0.3144 | 0.3141 |   0.2587 |              NA |        0.2606 | 7.09 eV    |
| 1A1 π→π\* | 0.3593 | 0.3422 |   0.3598 |              NA |            NA |            |
| 3A2 n→π\* | 0.1378 | 0.1260 |   0.1312 |          0.1333 |        0.1286 | 3.50 eV    |
| 3A1 π→π\* | 0.1823 | 0.0809 |   0.2229 |          0.2228 |            NA |            |

Table 7.4: Formaldehyde: selected vertical excitation energies (Eh) from
CIS, TDHF and EOM-CCSD in aug-cc-pVDZ, EOM-CCSD in cc-pVDZ, and
approximate experimental values (literature).

- **n→π\***: CIS is too high by 18 mEh, as expected for a method without
  correlation; TDHF is a little lower, and EOM-CCSD is within 1 mEh of
  the experimental value. The state hardly depends on diffuse functions
  (compare the cc-pVDZ column): it is a compact valence state.
- **n→3s Rydberg**: with diffuse functions EOM-CCSD is within 2 mEh of
  experiment. Without them (cc-pVDZ) there is no Rydberg orbital to go
  to, and the state is missing from the low-lying spectrum altogether:
  Rydberg states need diffuse basis functions.
- **Triplets**: the 3A₂ n→π\* state lies below its singlet, as Hund’s
  rule suggests (exchange stabilises the triplet). For the π→π\* triplet
  TDHF gives far too low a value, 0.0809 Eh against 0.2229 Eh from
  EOM-CCSD. This is a known failure: the RHF ground state of a double
  bond is close to a *triplet instability* (a UHF solution of lower
  energy nearly exists), and TDHF, which is the stability analysis of HF
  in another form, then collapses the triplet excitation energy towards
  zero. CIS does not have this problem.

### 7.5 The absorption spectrum

An absorption spectrum shows how strongly light is absorbed as a
function of its energy (or wavelength, $`\lambda = hc/E`$; in these
units $`\lambda/\text{nm} = 45.563/(E/\text{Eh})`$, so 0.15 Eh is about
300 nm). A calculation gives a list of excited states, each with a
*vertical* excitation energy (at the ground-state geometry) and an
oscillator strength $`f`$. These are drawn as **sticks**: one line per
state, at its energy, with height $`f`$. A real band is not a line: the
molecule also starts to vibrate (a vibrational progression), it rotates,
and the spectrometer has a finite resolution. The usual way to mimic
this is to **broaden** each stick with a Gaussian of chosen width, here
0.15 eV (0.0055 Eh) full width at half maximum, and add them up. The
width is a choice for display, not a result of the calculation, and the
broadened curve has the height of $`f`$ only for isolated sticks.

What to look for when comparing with an observed spectrum:

- **Positions.** The calculated energies are vertical; observed bands
  are given by their maximum or by their electronic origin (0-0 band).
  The two differ by up to a few tenths of an eV when the excited-state
  geometry differs from the ground-state one (as for n→π\*, where the
  molecule becomes pyramidal), and very little for Rydberg states, whose
  geometry is close to that of the cation.
- **Intensities.** $`f`$ decides which bands are seen.
  Symmetry-forbidden states ($`f = 0`$) can still appear weakly when
  vibrations lower the symmetry (*vibronic* or Herzberg-Teller
  intensity), which is the case for the n→π\* band of formaldehyde. CIS
  and TDHF give somewhat different $`f`$ values for the same state,
  because TDHF includes the ground-state response (the $`\mathbf{B}`$
  matrix).
- **Completeness.** Each electronic state gives one stick, and a basis
  set can only describe as many states as it has suitable functions.
  aug-cc-pVDZ has one set of diffuse functions, enough for the lowest
  Rydberg states (3s, 3p) but not for the higher members of the Rydberg
  series (3d, 4s, 4p, …), which crowd together below the ionisation
  energy (10.87 eV, 0.400 Eh). In aug-cc-pVDZ only 11 singlet states lie
  below 12 eV. Above the ionisation energy the real spectrum is a
  continuum, and the discrete states that a finite basis gives there are
  a coarse, basis-dependent imitation of it.
- **Vibrational structure.** The observed spectrum has many more spikes
  than any list of electronic states: each electronic band is a
  progression of sharp vibronic bands (the n→π\* band of formaldehyde
  alone has dozens), and each of those has rotational structure.
  Computing them needs the vibrational levels of both states
  (Franck-Condon factors), which is beyond this example.

To describe the Rydberg series, the spectrum below uses aug-cc-pVDZ plus
a set of very diffuse **Rydberg functions** (even-tempered s, p and d
Gaussians with exponents down to 0.001 bohr⁻²) on a ghost atom, a centre
without nucleus or electrons, at the middle of the C=O bond. This is the
usual way to add Rydberg functions: one centre is enough because a
Rydberg orbital is much larger than the molecule. With this basis (95
functions) CIS and TDHF are computed for 60 states and EOM-CCSD for 20.
EOM-CCSD takes about a minute here, so the chunk is cached; it returns
plain data (energies, oscillator strengths, labels):

``` r

# Even-tempered diffuse s, p and d functions for a ghost atom "X"
ryd_basis <- c(lapply(c(0.0219, 0.0080, 0.0029, 0.0011), function(a) list(0L, c(a, 1))),
               lapply(c(0.0170, 0.0062, 0.0023, 0.0009), function(a) list(1L, c(a, 1))),
               lapply(c(0.0150, 0.0055, 0.0020),         function(a) list(2L, c(a, 1))))
t_ryd <- system.time(out_ryd <- local({     # keep PySCF objects local: only data is cached
  mol_r <- gto_M(atom = paste(h2co, "X 0 0 0.6", sep = "; "), symmetry = TRUE, verbose = 0,
                 basis = list(C = "aug-cc-pvdz", O = "aug-cc-pvdz", H = "aug-cc-pvdz", X = ryd_basis))
  mf_r <- scf_RHF(mol_r); mf_r$conv_tol <- 1e-9; mf_r$kernel()
  orb_r <- orbital_names(mf_r); nocc_r <- sum(mf_r$mo_occ > 0); W_r <- valence_projector(mf_r)
  ryd <- list()
  for (method in c("CIS", "TDHF")) {
    td <- if (method == "CIS") mf_r$TDA() else mf_r$TDHF()
    td$nstates <- 60L; td$kernel()
    lab <- t(sapply(seq_along(td$e), function(k) label_state(td$xy[[k]][[1]], orb_r, mol_r, nocc_r, W_r)))
    ryd[[method]] <- data.frame(method, lab, energy = as.vector(td$e),
                                f = as.vector(td$oscillator_strength()))
  }
  cc_r <- cc_CCSD(mf_r, frozen = 2L); cc_r$kernel()            # C 1s and O 1s frozen
  eom_r <- eom_mod$EOMEESinglet(cc_r)
  res <- eom_r$kernel(nroots = 20L)
  v <- res[[2]]; if (is.matrix(v)) v <- lapply(seq_len(nrow(v)), function(k) v[k, ])
  lab <- t(sapply(seq_along(v), function(k) {
    r1 <- eom_r$vector_to_amplitudes(v[[k]])[[1]]          # rows: non-frozen occupied orbitals
    r1 <- rbind(matrix(0, 2, ncol(r1)), r1)                 # add the two frozen core rows back
    label_state(r1, orb_r, mol_r, nocc_r, W_r)
  }))
  ryd[["EOM-CCSD"]] <- data.frame(method = "EOM-CCSD", lab, energy = as.vector(res[[1]]), f = NA)
  ryd <- do.call(rbind, ryd)
  rownames(ryd) <- NULL
  list(ryd = ryd, functions = mol_r$nao)
}))[["elapsed"]]
ryd <- out_ryd$ryd
c(functions = out_ryd$functions, seconds = t_ryd)
```

    functions   seconds
       95.000   108.321 

``` r

table(method = ryd$method, below_12_eV = ryd$energy < 12 / hartree_eV)
```

              below_12_eV
    method     FALSE TRUE
      CIS         24   36
      EOM-CCSD     0   20
      TDHF        24   36

[Figure 7.2](#fig-h2co-spectrum) shows the broadened CIS and TDHF
spectra in this basis with their sticks, and the EOM-CCSD singlet states
as ticks at the bottom (PySCF does not compute EOM-CCSD oscillator
strengths here). The bottom axis is the energy in Eh, the top axis the
corresponding wavelength in nm. The grey bands and dotted lines mark the
**observed** spectrum (literature positions): the weak, highly
structured n→π\* band between 240 and 380 nm, the sharp n→3s Rydberg
band at 175.0 nm, the two n→3p bands at 155.6 and 152.5 nm, the broad
continuum that starts below about 157 nm, and the first ionisation
energy.

``` r

nm_per_Eh <- 45.56335                                  # lambda (nm) = 45.56335 / E (Eh)
# Observed bands (literature): wavelength in nm
obs_lines <- data.frame(nm = c(175.0, 155.6, 152.5),
                        label = c("n→3s (¹B₂)", "n→3p (¹A₁)", "n→3p (¹B₂)"))
obs_lines$E <- nm_per_Eh / obs_lines$nm
E_npi_band <- nm_per_Eh / c(380, 240)                  # weak n→π* band, 240-380 nm
E_continuum <- nm_per_Eh / 157                         # broad continuum below ~157 nm
E_IE <- 10.87 / hartree_eV                             # first ionisation energy

spec_cols <- c(CIS = "#d95f02", TDHF = "#2166ac")
specs <- lapply(names(spec_cols), function(m) {
  x <- ryd[ryd$method == m, ]
  td_spectrum(data.frame(energy = x$energy, f = x$f, label = paste(x$symmetry, x$character)),
              fwhm = 0.15, range = c(3, 12), unit = "Eh")
})
names(specs) <- names(spec_cols)
eom_s <- ryd[ryd$method == "EOM-CCSD", ]
plot_spectrum(specs, colors = c(spec_cols, "EOM-CCSD states" = "#1b9e77"),
              reference = data.frame(value = c(obs_lines$E, E_IE),
                                     label = c(obs_lines$label, "ionisation 10.87 eV"),
                                     linetype = c("dotted", "dotted", "dotted", "dashed")),
              states = data.frame(value = eom_s$energy, series = "EOM-CCSD states",
                                  label = paste(eom_s$symmetry, eom_s$character)),
              bands = data.frame(from = c(E_npi_band[1], E_continuum),
                                 to = c(E_npi_band[2], 12 / hartree_eV),
                                 label = c("observed n→π* band (weak)", "observed continuum")),
              wavelength_axis = TRUE)
```

Figure 7.2: Formaldehyde, aug-cc-pVDZ + Rydberg functions: CIS and TDHF
absorption spectra (lines, 0.15 eV FWHM Gaussians) and sticks, EOM-CCSD
singlet states (ticks at the bottom), and the observed bands (grey,
literature positions). Bottom axis energy, top axis wavelength; dark
(A₂) states have f = 0.

The lowest EOM-CCSD states in this basis are listed in
[Table 7.5](#tbl-h2co-rydberg), to be read next to the observed band
positions:

``` r

eom_tab <- eom_s[eom_s$energy < E_IE, c("symmetry", "character", "valence_weight", "energy")]
eom_tab$nm <- nm_per_Eh / eom_tab$energy
knitr::kable(eom_tab, digits = c(0, 0, 0, 4, 1), row.names = FALSE,
             col.names = c("symmetry", "character", "valence weight", "energy (Eh)", "λ (nm)"))
```

| symmetry | character | valence weight | energy (Eh) | λ (nm) |
|:---------|:----------|:---------------|------------:|-------:|
| A2       | n→π\*     | 0.95           |      0.1484 |  307.0 |
| B2       | n→Ryd     | 0.24           |      0.2581 |  176.5 |
| B2       | n→Ryd     | 0.13           |      0.2883 |  158.0 |
| A1       | n→Ryd     | 0.09           |      0.2927 |  155.7 |
| A2       | n→Ryd     | 0.00           |      0.3008 |  151.5 |
| B2       | n→Ryd     | 0.09           |      0.3270 |  139.3 |
| B2       | n→Ryd     | 0.01           |      0.3336 |  136.6 |
| A1       | n→Ryd     | 0.06           |      0.3359 |  135.7 |
| B1       | n→Ryd     | 0.00           |      0.3359 |  135.6 |
| B2       | n→Ryd     | 0.02           |      0.3366 |  135.4 |
| A2       | n→Ryd     | 0.00           |      0.3387 |  134.5 |
| B2       | n→Ryd     | 0.03           |      0.3434 |  132.7 |
| A1       | n→Ryd     | 0.03           |      0.3443 |  132.3 |
| B1       | σ→π\*     | 0.95           |      0.3459 |  131.7 |
| A2       | n→Ryd     | 0.00           |      0.3467 |  131.4 |
| B2       | n→Ryd     | 0.04           |      0.3554 |  128.2 |
| A1       | n→Ryd     | 0.28           |      0.3572 |  127.6 |
| B2       | n→Ryd     | 0.00           |      0.3586 |  127.1 |
| B1       | n→Ryd     | 0.00           |      0.3599 |  126.6 |
| B2       | n→Ryd     | 0.01           |      0.3602 |  126.5 |

Table 7.5: Formaldehyde, EOM-CCSD singlet states below the first
ionisation energy in aug-cc-pVDZ plus Rydberg functions: symmetry,
character, valence weight, energy and wavelength.

How the calculations compare with the observed spectrum:

- The computed n→π\* state (EOM-CCSD 307 nm) lies inside the observed
  near-UV band, which is weak because the transition is
  symmetry-forbidden and borrows its intensity from vibrations; the
  calculations, at the symmetric geometry, give $`f = 0`$.
- The first allowed band is the n→3s Rydberg transition. EOM-CCSD places
  it at 176.5 nm, close to the observed 175.0 nm. The next two Rydberg
  states correspond to the observed n→3p bands: the A₁ state at 155.7 nm
  matches the observed 155.6 nm band, while the B₂ state at 158.0 nm
  lies on the other side of it (observed 152.5 nm), so the order of the
  two 3p states is reversed; a larger basis and triple excitations would
  be needed to settle them. CIS and TDHF put n→3s at 145 and 145 nm, too
  high in energy (too short in wavelength), the typical error of methods
  without correlation for Rydberg states.
- With the extra diffuse functions there are many more states, most of
  them n→Rydberg (3d, 4s, 4p, …), crowding together towards the
  ionisation energy, as the Rydberg series do in the observed spectrum.
  The states above the ionisation energy (right of the dashed line)
  imitate the continuum and change with the basis.
- The strong CIS and TDHF peaks around 0.33-0.36 Eh (125-140 nm) contain
  the valence π→π\* excitation, mixed with Rydberg states (see the hover
  labels). In the observed spectrum the π→π\* state is likewise spread
  over many bands above about 8.2 eV (150 nm).
- Even with all these states, the calculation gives one stick per
  electronic state; the observed spectrum is richer still, because every
  electronic band carries its own vibrational (and rotational)
  structure.

**Summary of the example.** The lowest excited state of formaldehyde is
the dark ¹A₂ n→π\* state ([Figure 7.1](#fig-h2co-view)): EOM-CCSD places
it at 0.1485 Eh against the experimental 0.1496 Eh, while CIS is 18 mEh
too high ([Table 7.4](#tbl-h2co-selected)). The n→3s Rydberg state needs
diffuse functions; with them EOM-CCSD comes within 2 mEh of experiment.
TDHF collapses the π→π\* triplet to 0.0809 Eh (EOM-CCSD 0.2229 Eh), a
sign of the near triplet instability of RHF. With extra Rydberg
functions the computed spectrum gains the Rydberg series
([Figure 7.2](#fig-h2co-spectrum), [Table 7.5](#tbl-h2co-rydberg)), and
EOM-CCSD puts n→3s at 176.5 nm against the observed 175.0 nm.
