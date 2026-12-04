# Density functional theory for small molecules: functionals, grids and properties

Hartree-Fock (HF) describes the electrons by one Slater determinant and
misses the correlation energy, which the post-HF methods recover at a
steeply growing cost (see the companion pages of simple HF examples and
of post-HF examples). **Density functional theory** (DFT) takes another
route. Hohenberg and Kohn (1964) proved that the ground-state electron
density $`\rho(\mathbf r)`$, a function of only three coordinates,
determines the energy and every other ground-state property: the energy
is a *functional* of the density, $`E[\rho]`$. The exact functional is
unknown, so every practical DFT calculation uses an approximation to it,
the **exchange-correlation functional**. Its quality, and not a
systematic expansion as in post-HF methods, decides how good the result
is. Approximate functionals form a hierarchy, Perdew’s Jacob’s ladder
([Figure 1](#fig-jacobs-ladder)): each rung adds an ingredient from
which the exchange-correlation energy is computed. Section
[2](#sec-functionals) introduces the rungs used here
([Table 2.1](#tbl-rungs)).

``` r

library(Ouroboros)

# Colours used for the methods on this page
method_cols <- c(HF = "#7f7f7f", SVWN = "#a6cee3", PBE = "#1f78b4",
                 TPSS = "#33a02c", B3LYP = "#e31a1c", PBE0 = "#ff7f00",
                 SCAN = "#6a3d9a", "r²SCAN" = "#cab2d6", MP2 = "#b15928",
                 "B3LYP (VWN5)" = "#fb9a99", "CCSD(T)" = "#1a1a1a")

# ggplot2 by default, plotly with interactive = TRUE
plot_jacobs_ladder(method_cols, interactive = TRUE)
```

Figure 1: Jacob’s ladder of density functionals (Perdew, 2001): each
rung adds an ingredient to the exchange-correlation energy. Functionals
with a coloured dot are used on this page, in the colours of the later
figures (HF in grey); PBE, TPSS, SCAN and PBE0 are non-empirical, B3LYP
is fitted to experimental data. Hover over a name for its year, PySCF xc
string and fraction of exact exchange; [Table 2.1](#tbl-rungs) lists the
rungs used here.

This page compares DFT with HF on small molecules, one example at a
time:

1.  [Water: HF and Kohn-Sham total energies](#hf-vs-ks): HF, PBE and
    B3LYP; the Kohn-Sham equations next to Roothaan-Hall, the energy
    split into its terms, a Kohn-Sham SCF written out in R, and why a
    DFT energy is not an upper bound to the exact energy.
2.  [Water: a ladder of exchange-correlation
    functionals](#sec-functionals): SVWN, PBE, TPSS, B3LYP and PBE0
    against HF; energy terms, dipole moment, ionisation energy by ΔSCF
    and from the HOMO, the potential far from the molecule, and the cost
    of each rung.
3.  [Hydrogen molecule: bond breaking in HF and DFT](#h2-curves): RHF,
    UHF, RKS and UKS with PBE and B3LYP against FCI; bond length and
    binding energy, static correlation and broken symmetry, H₂⁺ and the
    self-interaction error, and the energy of fractional electrons.
4.  [Water: the numerical integration grid](#grids): how DFT grids are
    built, the grid points around water, convergence of PBE, B3LYP, TPSS
    and SCAN energies with the grid level, cost, and the orientation
    dependence of the result.
5.  [Water: the electron density](#density): HF, PBE, B3LYP and other
    functionals against a CCSD density; displaced electrons, compact and
    diffuse densities, 3D difference densities and profiles.
6.  [Water: geometry optimisation and vibrations](#geomopt-dft):
    optimised structures from HF, LDA, GGAs, meta-GGAs, hybrids and MP2
    against the experimental equilibrium structure; the grid response of
    the gradient (SCAN); harmonic frequencies and normal modes.
7.  [Dipole moments, quadrupoles and atomic charges](#sec-dipoles): the
    HF molecule, water and CO₂ with all functionals and five basis sets
    against finite-field CCSD(T); diffuse functions, the CO₂ quadrupole,
    Mulliken, meta-Löwdin, IAO and ESP charges, and the electrostatic
    potential in 3D.
8.  [Spin-polarised O₂: the triplet ground state](#sec-o2): UHF, ROHF,
    UKS-PBE and UKS-B3LYP; spin contamination, the closed-shell and
    broken-symmetry singlets and the ¹Δ_(g) energy by the sum method, α
    and β orbital energies, the spin density, bond length and vibration.
9.  [Atomisation energies](#sec-atomisation): H₂O, CH₄ and O₂ with seven
    methods against W4 references; LDA overbinding, the GGA error for
    O₂, hybrids; basis-set convergence of DFT against CCSD(T) and its
    extrapolation; the HF part with UHF and ROHF references.
10. [Excited states: TDDFT for formaldehyde](#sec-tddft): CIS, TDHF and
    TDDFT with PBE, B3LYP, PBE0 and the range-separated hybrids
    CAM-B3LYP and ωB97X against theoretical best estimates; Rydberg
    states and the Kohn-Sham ionisation threshold, triplets and the
    Tamm-Dancoff approximation, absorption spectra.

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
dft <- pyscf_import("dft")
fci <- pyscf_import("fci")

# Ouroboros plot functions return ggplot2 figures for papers; here, on a
# web page, they return interactive plotly versions instead
options(Ouroboros.interactive = TRUE)

# Water near its experimental geometry (Å), as on the HF and post-HF pages
water <- "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692"

# One basis for the whole page unless an example varies it
basis <- "cc-pvtz"

# The method colours (method_cols) are defined with @fig-jacobs-ladder
```

## 1 Water: Hartree-Fock and Kohn-Sham total energies

### 1.1 From Hartree-Fock to Kohn-Sham

The HF energy of a closed-shell molecule with doubly occupied orbitals
$`\phi_i`$ and density $`\rho = 2\sum_i |\phi_i|^2`$ is

``` math
E_\text{HF} = \underbrace{2\sum_i \langle \phi_i | -\tfrac12\nabla^2 | \phi_i\rangle}_{T}
 + \underbrace{\int v_\text{ne}\,\rho\,d\mathbf r}_{V_\text{ne}}
 + \underbrace{\tfrac12 \iint \frac{\rho(\mathbf r)\rho(\mathbf r')}{|\mathbf r - \mathbf r'|}\,d\mathbf r\,d\mathbf r'}_{J}
 + E_x^\text{HF} + E_\text{nuc},
```

with the exact (HF) exchange energy
$`E_x^\text{HF} = -\sum_{ij} (ij|ji)`$ built from the orbitals.
Everything the electrons do beyond moving in this average field, the
correlation energy, is missing.

Kohn and Sham (1965) wrote the exact energy in the same form. They
introduced a fictitious system of non-interacting electrons that has
*the same density* as the real molecule. Its kinetic energy $`T_s`$ and
the classical terms are computed exactly from orbitals, and everything
else goes into one term:

``` math
E_\text{KS}[\rho] = T_s + V_\text{ne} + J + E_\text{xc}[\rho] + E_\text{nuc}.
```

The exchange-correlation energy $`E_\text{xc}`$ contains exchange,
correlation, and the small difference between the true kinetic energy
and $`T_s`$. If $`E_\text{xc}`$ were known exactly, this single
determinant of Kohn-Sham orbitals would give the exact energy. The
approximations differ in what $`E_\text{xc}`$ is allowed to depend on:

- **LDA** (local density approximation, e.g. SVWN): only on $`\rho`$ at
  each point, as in a uniform electron gas.
- **GGA** (generalised gradient approximation, e.g. **PBE**, 1996): also
  on the gradient $`|\nabla\rho|`$.
- **Hybrid** functionals (e.g. **B3LYP**, 1994) mix in a fraction of
  exact HF exchange. B3LYP is
  ``` math
  E_\text{xc}^\text{B3LYP} = 0.08\,E_x^\text{Slater} + 0.72\,E_x^\text{B88}
    + 0.20\,E_x^\text{HF} + 0.19\,E_c^\text{VWN} + 0.81\,E_c^\text{LYP},
  ```
  three parameters fitted to experimental thermochemistry.

Minimising $`E_\text{KS}`$ with respect to the orbitals gives the
**Kohn-Sham equations**. In a basis $`\chi_\mu`$ they have exactly the
matrix form of the Roothaan-Hall equations of HF (section “Roothaan-Hall
equations by hand” on the HF page),

``` math
\mathbf F\,\mathbf C = \mathbf S\,\mathbf C\,\boldsymbol\varepsilon ,
```

and only the Fock matrix differs:

|  | Fock matrix $`\mathbf F`$ | exchange-correlation |
|----|----|----|
| HF | $`\mathbf h + \mathbf J - \tfrac12\mathbf K`$ | exact exchange, no correlation |
| Kohn-Sham, LDA/GGA (PBE) | $`\mathbf h + \mathbf J + \mathbf V^\text{xc}`$ | approximate exchange and correlation |
| Kohn-Sham, hybrid (B3LYP) | $`\mathbf h + \mathbf J - \tfrac{a}{2}\mathbf K + \mathbf V^\text{xc}`$ | fraction $`a`$ of exact exchange ($`a = 0.20`$) |

Here $`\mathbf h`$ is the one-electron (kinetic + nuclear attraction)
matrix and $`\mathbf J`$, $`\mathbf K`$ the Coulomb and exchange
matrices of the HF page. The new matrix
$`V^\text{xc}_{\mu\nu} = \int \chi_\mu(\mathbf r)\, v_\text{xc}(\mathbf r)\, \chi_\nu(\mathbf r)\, d\mathbf r`$
with the potential $`v_\text{xc} = \delta E_\text{xc}/\delta\rho`$ has
no closed form for Gaussian basis functions. It is integrated
**numerically**, as a weighted sum over grid points $`\mathbf r_g`$
around the atoms,
$`V^\text{xc}_{\mu\nu} \approx \sum_g w_g\,\chi_\mu(\mathbf r_g)\,v_\text{xc}(\mathbf r_g)\,\chi_\nu(\mathbf r_g)`$.
The grid is the first practical difference from HF (a later example
looks at its accuracy). The SCF loop is otherwise the same: guess a
density, build $`\mathbf F`$, solve, rebuild, until nothing changes.

### 1.2 Three calculations

Water in the cc-pVTZ basis, with HF and with Kohn-Sham PBE and B3LYP. In
PySCF, [`dft_RKS()`](https://rdrr.io/pkg/RPySCF/man/dft_RKS.html)
(restricted Kohn-Sham) takes the functional as its `xc` attribute; the
rest is used just like
[`scf_RHF()`](https://rdrr.io/pkg/RPySCF/man/scf_RHF.html).

``` r

mol <- pyscf_M(atom = water, basis = basis, verbose = 0L)

run_method <- function(method) {
  mf <- if (method == "HF") scf_RHF(mol) else {
    ks <- dft_RKS(mol)
    ks$xc <- tolower(method)       # "pbe", "b3lyp"
    ks
  }
  seconds <- system.time(mf$kernel())[["elapsed"]]
  attr(mf, "seconds") <- seconds
  mf
}
mfs <- lapply(c(HF = "HF", PBE = "PBE", B3LYP = "B3LYP"), run_method)

grid_points <- length(mfs$PBE$grids$weights)
data.frame(method   = names(mfs),
           energy_Eh = sapply(mfs, function(m) m$e_tot),
           converged = sapply(mfs, function(m) m$converged),
           cycles   = sapply(mfs, function(m) m$cycles),
           seconds  = sapply(mfs, attr, "seconds"),
           row.names = NULL) |>
  knitr::kable(digits = c(0, 6, 0, 0, 2), format.args = list(digits = 12))
```

| method |  energy_Eh | converged | cycles | seconds |
|:-------|-----------:|:----------|-------:|--------:|
| HF     | -76.057127 | TRUE      |      8 |    0.05 |
| PBE    | -76.372843 | TRUE      |      8 |    0.17 |
| B3LYP  | -76.459816 | TRUE      |      7 |    0.16 |

Table 1.1: Water (cc-pVTZ): total energy, convergence, SCF cycles and
wall-clock time of HF, PBE and B3LYP.

``` r

c(basis_functions = mol$nao_nr(), grid_points = grid_points,
  grid_level = mfs$PBE$grids$level)
```

    basis_functions     grid_points      grid_level
                 58           33704               3 

All three converge in a few cycles and take a fraction of a second. The
cost of a DFT calculation is similar to HF: the new term
$`\mathbf V^\text{xc}`$ on 33,704 grid points is cheap next to the
two-electron integrals. A hybrid also needs the exchange matrix
$`\mathbf K`$, just as HF does, while PBE does not; the next example
compares the costs on a larger molecule.

The DFT energies are much lower than HF: PBE by 0.316 Eh and B3LYP by
0.403 Eh. The post-HF page put the correlation energy of water at about
0.37 Eh (the HF limit −76.068 Eh against the approximate exact
non-relativistic energy −76.438 Eh), so both functionals capture a
correlation-like energy of the right size. Where does it come from?

### 1.3 The energy split into its terms

The terms of both energy expressions can be evaluated from each
converged density matrix $`\mathbf D`$ (with
$`\rho = \sum_{\mu\nu} D_{\mu\nu}\chi_\mu\chi_\nu`$):
$`T = \operatorname{tr}(\mathbf D\,\mathbf T)`$,
$`V_\text{ne} = \operatorname{tr}(\mathbf D\,\mathbf V)`$,
$`J = \tfrac12\operatorname{tr}(\mathbf D\,\mathbf J)`$, and exact
exchange
$`E_x^\text{HF} = -\tfrac14\operatorname{tr}(\mathbf D\,\mathbf K)`$.
The DFT exchange and correlation parts are integrated separately on the
grid with PySCF’s `NumInt$nr_rks()`, which returns the electron count,
the energy and the $`\mathbf V^\text{xc}`$ matrix for a functional and a
density; in PySCF’s notation `"pbe,"` is PBE exchange only and `",pbe"`
PBE correlation only (B3LYP is split as in its formula above).
Ouroboros’
[`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md)
does exactly this for a list of HF and Kohn-Sham results. `E_x_HF` is
the exact-exchange part (all exchange for HF, 20 % for B3LYP), `E_x_DFT`
the functional’s own exchange, and `residual` checks that the terms add
up to the total energy that PySCF reported.

``` r

terms <- energy_decomposition(mfs)
knitr::kable(terms[, c("method", "T", "V_ne", "J", "E_x_HF", "E_x_DFT", "E_c",
                       "E_nuc", "E_total", "residual")],
             digits = 6, row.names = FALSE, format.args = list(digits = 12))
```

| method | T | V_ne | J | E_x_HF | E_x_DFT | E_c | E_nuc | E_total | residual |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HF | 76.003603 | -199.113315 | 46.821468 | -8.958418 | 0.000000 | 0.000000 | 9.189534 | -76.057127 | 0 |
| PBE | 76.027065 | -199.139377 | 46.806900 | 0.000000 | -8.930094 | -0.326872 | 9.189534 | -76.372843 | 0 |
| B3LYP | 76.085950 | -199.244545 | 46.860368 | -1.788296 | -7.123293 | -0.439533 | 9.189534 | -76.459816 | 0 |

Table 1.2: Terms of the total energy of water (Eh) from
energy_decomposition(); residual is the sum of the terms minus the total
energy.

The terms add up to the total energies to within 9e-13 Eh, so this is
the whole story. The large terms $`T`$, $`V_\text{ne}`$ and $`J`$ are
almost the same in all three methods: the densities are similar. The
differences are easier to read relative to HF, in mEh. For each
functional, the bars show how much each term changes, and “exchange +
correlation” compares the complete $`E_\text{xc}`$ with the HF exchange:

``` r

plot_energy_decomposition(terms, reference = "HF", colors = method_cols)
```

Figure 1.1: Change of each energy term of water relative to HF (mEh) for
PBE and B3LYP.

The density adjusts a little: in DFT the electrons are pulled slightly
closer to the nuclei ($`V_\text{ne}`$ more negative) at the price of a
larger kinetic energy, and these changes nearly cancel. The energy gain
comes from the exchange-correlation term. How much of it is exchange and
how much correlation? The exact exchange of the Kohn-Sham orbitals can
be computed as well (column `exact_exchange` of
[`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md)),
and compared with what each functional uses for exchange:

``` r

xc_tab <- with(terms, data.frame(
  method = method,
  exchange_used_Eh = E_x_HF + E_x_DFT,
  exact_exchange_same_orbitals_Eh = exact_exchange,
  exchange_error_mEh = 1000 * (E_x_HF + E_x_DFT - exact_exchange),
  correlation_Eh = E_c))
knitr::kable(xc_tab, digits = c(0, 6, 6, 1, 6), format.args = list(digits = 12))
```

| method | exchange_used_Eh | exact_exchange_same_orbitals_Eh | exchange_error_mEh | correlation_Eh |
|:---|---:|---:|---:|---:|
| HF | -8.958418 | -8.958418 | 0.0 | 0.000000 |
| PBE | -8.930094 | -8.933261 | 3.2 | -0.326872 |
| B3LYP | -8.911589 | -8.941481 | 29.9 | -0.439533 |

Table 1.3: Exchange used by each method against the exact exchange of
its own orbitals, and the correlation energy (Eh; exchange error in
mEh).

- **Exchange is the large part** of $`E_\text{xc}`$ (about −8.9 Eh), and
  PBE reproduces the exact exchange of its own orbitals to 3.2 mEh,
  about 0.04 %. This small error in a large number is typical for GGAs,
  and is not the whole truth: locally, point by point, the approximate
  and exact exchange holes differ much more, and the errors partly
  cancel in the integral.
- **Correlation**, which HF lacks entirely, is -0.327 Eh in PBE and
  -0.440 Eh in B3LYP, against the about −0.37 Eh from the post-HF page.
  B3LYP’s exchange, on the other hand, is 30 mEh *less* negative than
  exact exchange, and the two errors partly cancel. The parameters of
  B3LYP were fitted to energy *differences* of molecules, not to the
  separate terms, so its exchange and correlation should not be read as
  approximations to the exact exchange and correlation energies one by
  one; only their sum has a meaning.
- The DFT correlation energy is not quite the same quantity as the
  wavefunction correlation energy $`E_\text{FCI} - E_\text{HF}`$ either:
  it is defined against the Kohn-Sham determinant, not against the HF
  determinant, and contains the kinetic part $`T - T_s`$.

### 1.4 The Kohn-Sham equations by hand

As on the HF page for Roothaan-Hall, the SCF loop can be written out in
R. The integrals $`\mathbf S`$, $`\mathbf h`$ and
$`(\mu\nu|\lambda\sigma)`$ are taken from PySCF, and so is the grid
part: `nr_rks()` returns $`E_\text{xc}`$ and $`\mathbf V^\text{xc}`$ for
the current density. The loop builds the Kohn-Sham matrix of the table
above,
$`\mathbf F = \mathbf h + \mathbf J - \tfrac{a}{2}\mathbf K + \mathbf V^\text{xc}`$,
solves $`\mathbf F\mathbf C = \mathbf S\mathbf C\boldsymbol\varepsilon`$
in the orthogonalised basis $`\mathbf X = \mathbf S^{-1/2}`$ and takes
the five lowest orbitals as occupied. Setting $`a = 1`$ and leaving out
the grid term gives back HF.

``` r

S   <- mol$intor("int1e_ovlp")
h   <- mol$intor("int1e_kin") + mol$intor("int1e_nuc")
eri <- mol$intor("int2e")                    # (mu nu|lambda sigma), n x n x n x n
n   <- nrow(S)
nocc <- mol$nelectron %/% 2
grids <- mfs$PBE$grids                       # the same grid as PySCF used
ni    <- dft$numint$NumInt()                 # PySCF's numerical integrator

coulomb  <- function(D) matrix(matrix(eri, n^2, n^2) %*% c(D), n, n)
exchange <- function(D) matrix(matrix(aperm(eri, c(1, 3, 2, 4)), n^2, n^2) %*% c(D), n, n)
X <- with(eigen(S, symmetric = TRUE), vectors %*% diag(1 / sqrt(values)) %*% t(vectors))

solve_kohn_sham <- function(xc, a, max_cycles = 60, tol = 1e-9) {
  F <- h                                     # core guess: no electrons yet
  D <- NULL
  E_old <- 0
  for (cycle in seq_len(max_cycles)) {
    e  <- eigen(t(X) %*% F %*% X, symmetric = TRUE)
    C  <- X %*% e$vectors[, n:1]             # orbitals, lowest energy first
    eps <- rev(e$values)
    D_new <- 2 * C[, 1:nocc] %*% t(C[, 1:nocc])
    D <- if (is.null(D)) D_new else 0.5 * D + 0.5 * D_new   # damping
    J <- coulomb(D)
    K <- exchange(D)
    if (is.null(xc)) { E_xc <- 0; V_xc <- 0 } else {
      r <- ni$nr_rks(mol, grids, xc, D)     # list(n_electrons, E_xc, V_xc)
      E_xc <- r[[2]]; V_xc <- r[[3]]
    }
    F <- h + J - a / 2 * K + V_xc
    E <- sum(D * h) + 0.5 * sum(D * J) - a / 4 * sum(D * K) + E_xc + mol$energy_nuc()
    if (abs(E - E_old) < tol) break
    E_old <- E
  }
  list(energy = E, cycles = cycle, mo_energy = eps)
}

by_hand <- list(HF    = solve_kohn_sham(NULL, a = 1),
                PBE   = solve_kohn_sham("pbe", a = 0),
                B3LYP = solve_kohn_sham("b3lyp", a = 0.20))
data.frame(method = names(by_hand),
           by_hand_Eh = sapply(by_hand, `[[`, "energy"),
           PySCF_Eh   = sapply(mfs, function(m) m$e_tot),
           cycles     = sapply(by_hand, `[[`, "cycles"),
           row.names = NULL) |>
  transform(difference_Eh = by_hand_Eh - PySCF_Eh) |>
  knitr::kable(digits = c(0, 8, 8, 0, 10), format.args = list(digits = 12))
```

| method |   by_hand_Eh |     PySCF_Eh | cycles | difference_Eh |
|:-------|-------------:|-------------:|-------:|--------------:|
| HF     | -76.05712742 | -76.05712742 |     35 |         9e-10 |
| PBE    | -76.37284319 | -76.37284319 |     35 |         6e-10 |
| B3LYP  | -76.45981604 | -76.45981604 |     35 |         7e-10 |

Table 1.4: Kohn-Sham SCF written in R against PySCF (water, cc-pVTZ).

The hand-written loop reproduces PySCF’s energies. HF and Kohn-Sham DFT
are the same machine with a different Fock matrix; the loop needs more
cycles only because it uses simple damping (the new density is mixed
half and half with the old one), where PySCF accelerates convergence
with DIIS.

### 1.5 Is the DFT energy an upper bound?

The HF energy, and the CISD and FCI energies of the post-HF page, are
*variational*: by the variational principle they can never fall below
the exact energy, and they approach it from above as the basis grows. A
Kohn-Sham calculation is variational too, but only for its own,
approximate functional. Nothing keeps the result above the exact energy.

The functional itself also needs a closer look: “B3LYP” is not one
functional. The original B3LYP was defined in the Gaussian program with
the VWN correlation in its “RPA” form, while some other programs use the
VWN5 form. PySCF’s `"b3lyp"` is the Gaussian definition and `"b3lyp5"`
the other one. The series below runs HF, PBE and both forms of B3LYP
from cc-pVDZ to cc-pVQZ:

``` r

E_exact   <- -76.438     # approximate exact non-relativistic energy (literature, as on the post-HF page)
E_hf_lim  <- -76.067987  # HF limit, extrapolated on the HF page
functionals <- c(HF = "HF", PBE = "pbe", B3LYP = "b3lyp", "B3LYP (VWN5)" = "b3lyp5")
series <- do.call(rbind, lapply(c("cc-pVDZ", "cc-pVTZ", "cc-pVQZ"), function(bs) {
  m <- pyscf_M(atom = water, basis = bs, verbose = 0L)
  do.call(rbind, lapply(names(functionals), function(f) {
    mf <- if (f == "HF") scf_RHF(m) else { k <- dft_RKS(m); k$xc <- functionals[[f]]; k }
    data.frame(basis = bs, n_basis = m$nao_nr(), method = f, energy_Eh = mf$kernel())
  }))
}))
series$minus_exact_mEh <- 1000 * (series$energy_Eh - E_exact)
knitr::kable(reshape(series[, c("basis", "method", "energy_Eh")], idvar = "basis",
                     timevar = "method", direction = "wide"),
             digits = 6, row.names = FALSE, format.args = list(digits = 12),
             col.names = c("basis", names(functionals)))
```

| basis   |         HF |        PBE |      B3LYP | B3LYP (VWN5) |
|:--------|-----------:|-----------:|-----------:|-------------:|
| cc-pVDZ | -76.026772 | -76.333442 | -76.420369 |   -76.383215 |
| cc-pVTZ | -76.057127 | -76.372843 | -76.459816 |   -76.422709 |
| cc-pVQZ | -76.064792 | -76.383070 | -76.469628 |   -76.432542 |

Table 1.5: Total energies of water (Eh) from cc-pVDZ to cc-pVQZ; PySCF’s
b3lyp uses VWN-RPA, b3lyp5 VWN5.

``` r

series$basis <- factor(series$basis, levels = c("cc-pVDZ", "cc-pVTZ", "cc-pVQZ"))
plot_method_comparison(series, x = "basis", y = "energy_Eh", colour = "method",
                       colors = method_cols,
                       reference = data.frame(value = c(E_exact, E_hf_lim),
                                              label = c("approximate exact", "HF limit")),
                       hover = c("n_basis", "minus_exact_mEh"), ylab = "E (Eh)")
```

Figure 1.2: Total energy of water against the basis set; dashed lines:
the HF limit (top) and the approximate exact non-relativistic energy
(bottom).

The dashed lines are the approximate exact energy (bottom) and the HF
limit (top).

- Every method goes *down* as the basis grows, as a variational method
  should for its own energy expression. HF approaches the HF limit and
  stays far above the exact energy.
- PBE ends up 55 mEh above the exact energy in cc-pVQZ.
- B3LYP (Gaussian/PySCF definition) falls below the exact energy from
  cc-pVTZ on, and in cc-pVQZ it lies 32 mEh *below* it. HF, CISD or FCI
  could never do that. B3LYP with VWN5 lies 5 mEh above the exact
  energy: the choice of one correlation formula moves the total energy
  by about 37 mEh, far more than any chemical energy difference of
  interest. When comparing B3LYP numbers from different programs, check
  which form was used.

The lesson is that a DFT total energy is not a measure of quality: lower
is not better, and being close to the exact energy does not mean much.
What the functionals are built for, and what they do well, are energy
*differences* at fixed electron count: reaction energies, atomisation
energies, barriers and conformations, where the errors in the total
energies largely cancel (later examples on this page).

### 1.6 Orbital energies

The two theories produce orbitals and orbital energies in the same way,
but the numbers are quite different.
[`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md)
draws the levels of each converged calculation (here HOMO-3 to LUMO+3:
the valence orbitals 2a₁, 1b₂, 3a₁, 1b₁ and the first four virtuals,
starting with 4a₁ and 2b₂; the order is the same in all three methods)
side by side, with dashed lines joining the same orbital from one method
to the next; hover for the values:

``` r

plot_mo_levels(mfs, n = 3, unit = "Hartree")
```

Figure 1.3: Orbital energies of water from HF, PBE and B3LYP (HOMO-3 to
LUMO+3); blue occupied, grey virtual, dashed lines join the same
orbital.

The order of the orbitals is the same, but the Kohn-Sham levels are
shifted upwards and squeezed together: the HOMO (1b₁) lies at -0.504 Eh
in HF, -0.310 Eh in B3LYP and -0.249 Eh in PBE, and the HOMO-LUMO gap
shrinks from 0.647 Eh (HF) to 0.258 Eh (PBE). The measured first
ionisation energy, 12.62 eV, corresponds to −0.464 Eh. HF is close to it
(Koopmans’ theorem, HF page example 4), PBE is far off and B3LYP in
between, roughly in proportion to its 20 % of exact exchange. Why
Kohn-Sham orbital energies have a different meaning, and how ionisation
energies are obtained in DFT, is part of the next example.

**Summary of the example.** Kohn-Sham DFT solves the same matrix
equations as HF, with the exchange term replaced by an approximate
exchange-correlation potential integrated on a grid, at a similar cost.
The large energy terms ($`T`$, $`V_\text{ne}`$, $`J`$) are almost the
same as in HF; the DFT energies are lower because $`E_\text{xc}`$
contains correlation as well as exchange, and for B3LYP the errors of
its exchange and correlation parts partly cancel. A DFT total energy is
not an upper bound to the exact energy, and it depends on details of the
functional’s definition (B3LYP with VWN-RPA or VWN5), so total energies
are no measure of quality; energy differences are what the functionals
are made for. Kohn-Sham orbital energies lie higher and closer together
than HF ones.

## 2 Water: a ladder of exchange-correlation functionals

### 2.1 Jacob’s ladder

There are hundreds of exchange-correlation functionals. J. P. Perdew
ordered them as the rungs of a ladder (“Jacob’s ladder”, 2001,
[Figure 1](#fig-jacobs-ladder)), from the simplest to more and more
ingredients, each rung meant to be more accurate than the one below it.
[Table 2.1](#tbl-rungs) lists the four rungs used in this example:

| rung | $`E_\text{xc}`$ depends on | functional here (PySCF `xc`) | exact exchange |
|----|----|----|----|
| LDA | $`\rho`$ | SVWN (`"svwn"`: Slater exchange, VWN5 correlation) | 0 |
| GGA | $`\rho`$, $`\lvert\nabla\rho\rvert`$ | PBE (`"pbe"`, 1996) | 0 |
| meta-GGA | $`\rho`$, $`\lvert\nabla\rho\rvert`$, $`\tau = \tfrac12\sum_i \lvert\nabla\phi_i\rvert^2`$ | TPSS (`"tpss"`, 2003) | 0 |
| hybrid | the above + exact exchange | B3LYP (`"b3lyp"`, 1994), PBE0 (`"pbe0"`, 1999) | 20 %, 25 % |

Table 2.1: Rungs of Jacob’s ladder used in this example
([Figure 1](#fig-jacobs-ladder)), with the functional of each rung and
its PySCF `xc` string.

PBE, TPSS and PBE0 are *non-empirical*: their forms are fixed by exact
conditions the true functional must satisfy (uniform gas limit, scaling
relations, bounds), with no fit to molecules. PBE0 is simply
$`E_\text{xc} = \tfrac14 E_x^\text{HF} + \tfrac34 E_x^\text{PBE} + E_c^\text{PBE}`$.
B3LYP is *empirical*: its three parameters were fitted to measured
thermochemistry. Higher rungs (range-separated hybrids, double hybrids
with an MP2-like term, the random-phase approximation) are left out
here. The meta-GGA ingredient $`\tau`$, the kinetic energy density of
the orbitals, lets a functional recognise one-electron regions (such as
a lone H atom or a covalent bond) and the uniform gas.

The same water molecule and basis as in the first example, now with all
five functionals and HF. For each, the neutral molecule (restricted) and
the cation H₂O⁺ (doublet, unrestricted
[`scf_UHF()`](https://rdrr.io/pkg/RPySCF/man/scf_UHF.html)/[`dft_UKS()`](https://rdrr.io/pkg/RPySCF/man/dft_UKS.html))
give the total energy, the dipole moment, the orbital energies and, as
the energy difference cation − neutral, the ionisation energy (the
**ΔSCF** method of the post-HF page, example 5).

``` r

Eh_eV      <- 27.211386   # eV per Hartree
IE_exp     <- 12.62       # vertical ionisation energy of water (eV)
dipole_exp <- 1.855       # measured dipole moment of water (D)

functionals <- c(HF = "HF", SVWN = "svwn", PBE = "pbe", TPSS = "tpss",
                 B3LYP = "b3lyp", PBE0 = "pbe0")
cation <- pyscf_M(atom = water, basis = basis, charge = 1L, spin = 1L, verbose = 0L)

run_ladder <- function(name) {
  xc <- functionals[[name]]
  neutral <- if (xc == "HF") scf_RHF(mol) else { k <- dft_RKS(mol); k$xc <- xc; k }
  ion     <- if (xc == "HF") scf_UHF(cation) else { k <- dft_UKS(cation); k$xc <- xc; k }
  neutral$kernel()
  ion$kernel()
  list(neutral = neutral, ion = ion)
}
ladder  <- lapply(setNames(names(functionals), names(functionals)), run_ladder)
neutral <- lapply(ladder, `[[`, "neutral")

ni <- dft$numint$NumInt()
props <- do.call(rbind, lapply(names(ladder), function(m) {
  r   <- ladder[[m]]
  tab <- mo_table(r$neutral)
  data.frame(method     = m,
             exact_exchange_fraction = if (m == "HF") 1 else ni$hybrid_coeff(functionals[[m]]),
             energy_Eh  = r$neutral$e_tot,
             dipole_D   = sqrt(sum(r$neutral$dip_moment(unit = "Debye", verbose = 0L)^2)),
             homo_Eh    = tab$energy[tab$label == "HOMO"],
             lumo_Eh    = tab$energy[tab$label == "LUMO"],
             IE_dSCF_eV = (r$ion$e_tot - r$neutral$e_tot) * Eh_eV,
             S2_cation  = r$ion$spin_square()[[1]],
             converged  = r$neutral$converged && r$ion$converged)
}))
knitr::kable(props, digits = c(0, 2, 6, 3, 4, 4, 3, 4, 0),
             format.args = list(digits = 12))
```

| method | exact_exchange_fraction | energy_Eh | dipole_D | homo_Eh | lumo_Eh | IE_dSCF_eV | S2_cation | converged |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| HF | 1.00 | -76.057127 | 2.026 | -0.5044 | 0.1422 | 10.908 | 0.7569 | TRUE |
| SVWN | 0.00 | -75.898354 | 1.937 | -0.2544 | 0.0075 | 13.011 | 0.7519 | TRUE |
| PBE | 0.00 | -76.372843 | 1.869 | -0.2486 | 0.0092 | 12.619 | 0.7522 | TRUE |
| TPSS | 0.00 | -76.460211 | 1.871 | -0.2540 | 0.0178 | 12.435 | 0.7527 | TRUE |
| B3LYP | 0.20 | -76.459816 | 1.918 | -0.3098 | 0.0247 | 12.647 | 0.7525 | TRUE |
| PBE0 | 0.25 | -76.374396 | 1.922 | -0.3209 | 0.0423 | 12.473 | 0.7528 | TRUE |

Table 2.2: Water (cc-pVTZ) along Jacob’s ladder: total energy, dipole
moment, HOMO and LUMO energies, ΔSCF ionisation energy and ⟨S²⟩ of the
cation.

All calculations converge. The cations have $`\langle S^2\rangle`$ close
to 0.75, the value of a pure doublet, so spin contamination is no issue
here (it is larger in UHF than in UKS, a pattern that comes back with
O₂).

### 2.2 Total energies and their terms

``` r

ladder_terms <- energy_decomposition(neutral)
ladder_terms$exchange_error_mEh <- 1000 * with(ladder_terms,
  E_x_HF + E_x_DFT - exact_exchange)
knitr::kable(ladder_terms[, c("method", "E_x_HF", "E_x_DFT", "exact_exchange",
                              "exchange_error_mEh", "E_c", "E_total", "residual")],
             digits = c(0, 6, 6, 6, 1, 6, 6, 12), row.names = FALSE,
             format.args = list(digits = 12))
```

| method | E_x_HF | E_x_DFT | exact_exchange | exchange_error_mEh | E_c | E_total | residual |
|:---|---:|---:|---:|---:|---:|---:|---:|
| HF | -8.958418 | 0.000000 | -8.958418 | 0.0 | 0.000000 | -76.057127 | 0e+00 |
| SVWN | 0.000000 | -8.094271 | -8.903393 | 809.1 | -0.663375 | -75.898354 | 0e+00 |
| PBE | 0.000000 | -8.930094 | -8.933261 | 3.2 | -0.326872 | -76.372843 | 1e-12 |
| TPSS | 0.000000 | -9.025092 | -8.945130 | -80.0 | -0.329514 | -76.460211 | 0e+00 |
| B3LYP | -1.788296 | -7.123293 | -8.941481 | 29.9 | -0.439533 | -76.459816 | 0e+00 |
| PBE0 | -2.235969 | -6.701002 | -8.943874 | 6.9 | -0.328000 | -76.374396 | 0e+00 |

Table 2.3: Exchange and correlation parts along the ladder (Eh);
exchange error relative to the exact exchange of the same orbitals
(mEh).

``` r

plot_energy_decomposition(ladder_terms, reference = "HF", split_xc = TRUE,
                          colors = method_cols)
```

Figure 2.1: Energy terms of water relative to HF (mEh) along Jacob’s
ladder, with exchange and correlation shown separately.

The bars give each term relative to HF (in mEh); hover for the values.
Two things stand out:

- **LDA has the largest errors in both parts.** SVWN exchange is 809 mEh
  (9 %) less negative than exact exchange, and its correlation, -0.663
  Eh, is about twice the roughly −0.37 Eh of the post-HF page. The two
  errors cancel only in part: the SVWN total energy lies 540 mEh above
  the exact energy, even above HF. The uniform electron gas, the model
  behind LDA, is a poor picture of the rapidly varying density of an
  atom or molecule.
- **The gradient corrects most of that.** PBE exchange is within 3 mEh
  of exact exchange and its correlation -0.327 Eh is of the expected
  size; TPSS is closer still in total energy (-22 mEh from the exact
  energy, against +65 mEh for PBE), but not in each part: its exchange
  is 80 mEh *more* negative than exact exchange, so the higher rung
  gains in the sum, not term by term. The hybrids follow their parent
  functionals: PBE0 is close to PBE, B3LYP lies below the exact energy
  as in the first example.

As the first example showed, these total energies are not a ranking of
the functionals. The properties below are closer to what DFT is used
for.

### 2.3 Properties: dipole moment and ionisation energy

[`plot_method_comparison()`](https://akihav-utu.github.io/Ouroboros/reference/plot_method_comparison.md)
takes a long table, one value per method and property, and draws each
property in its own panel with the reference value as a dashed line
(hover for the numbers):

``` r

prop_long <- rbind(
  data.frame(method = props$method, property = "E - E(exact) (mEh)",
             value = 1000 * (props$energy_Eh - E_exact)),
  data.frame(method = props$method, property = "dipole moment (D)",
             value = props$dipole_D),
  data.frame(method = props$method, property = "ionisation energy, ΔSCF (eV)",
             value = props$IE_dSCF_eV))
prop_ref <- data.frame(property = c("E - E(exact) (mEh)", "dipole moment (D)",
                                    "ionisation energy, ΔSCF (eV)"),
                       value = c(0, dipole_exp, IE_exp),
                       label = c("approximate exact energy", "experiment", "experiment (vertical)"))
plot_method_comparison(prop_long, panel = "property", reference = prop_ref,
                       colors = method_cols, ylab = NULL, ncol = 3, digits = 4)
```

Figure 2.2: Energy relative to the approximate exact energy, dipole
moment and ΔSCF ionisation energy of water for each method; dashed
lines: reference values.

- **Dipole moment.** HF overestimates it (2.026 D against the measured
  1.855 D): without correlation the charge separation O^(δ−)–H^(δ+) is
  too large. All functionals come closer; PBE and TPSS (1.869, 1.871 D)
  are nearly on the measured value, the hybrids lie between them and HF.
  The basis has no diffuse functions; on the HF page, adding them
  lowered the dipole by about 0.03 D, which would move the hybrids
  closer and the GGAs slightly below experiment. Example 7 looks at
  this.
- **Ionisation energy by ΔSCF.** HF gives 10.91 eV, more than 1.5 eV too
  low: the correlation energy is larger for 10 than for 9 electrons, and
  HF misses it in both. Every functional is within about 0.4 eV of the
  measured 12.62 eV, PBE and B3LYP within a few hundredths. Here the
  errors of the two total energies cancel: this is the kind of energy
  difference DFT is good at, at no more cost than HF.

### 2.4 Orbital energies: Koopmans’ theorem does not carry over

In HF, Koopmans’ theorem identifies $`-\varepsilon_\text{HOMO}`$ with
the ionisation energy (frozen orbitals, no correlation; HF page example
4). Kohn-Sham theory has its own exact statement: **for the exact
functional, $`-\varepsilon_\text{HOMO}`$ equals the ionisation energy
exactly** (the ionisation potential theorem). The other KS orbital
energies have no such meaning, though in practice they are often good
approximations to valence ionisation energies after a constant shift.
How do the approximate functionals do?

``` r

ie_long <- rbind(
  data.frame(method = props$method, estimate = "−ε(HOMO)",
             value = -props$homo_Eh * Eh_eV,
             exact_exchange = props$exact_exchange_fraction),
  data.frame(method = props$method, estimate = "ΔSCF",
             value = props$IE_dSCF_eV,
             exact_exchange = props$exact_exchange_fraction))
plot_method_comparison(ie_long, colour = "estimate", lines = FALSE,
                       reference = data.frame(value = IE_exp, label = "experiment (vertical)"),
                       colors = c("−ε(HOMO)" = "#2166ac", "ΔSCF" = "#e6ab02"),
                       hover = "exact_exchange", ylab = "ionisation energy (eV)", digits = 4)
```

Figure 2.3: Ionisation energy of water from −ε(HOMO) and from ΔSCF for
each method; dashed line: experiment (vertical, 12.62 eV).

While ΔSCF works for every functional, $`-\varepsilon_\text{HOMO}`$ is
far too small for the LDA, GGA and meta-GGA, 6.8 to 6.9 eV instead of
12.62 eV, only about half of it. The hybrids recover part of the gap
(8.4 and 8.7 eV), roughly in proportion to their exact exchange (hover
shows the fraction), and HF overshoots (13.7 eV). The HOMO energy
therefore says more about the functional than about the molecule, and
approximate Kohn-Sham HOMO-LUMO gaps are much smaller than real
excitation or fundamental gaps. Why?

### 2.5 Why the Kohn-Sham HOMO is too high: the potential far from the molecule

An electron far away from a neutral molecule should feel the attraction
of the positive ion it leaves behind, $`-1/r`$. In Kohn-Sham theory that
attraction must come from the exchange-correlation potential
$`v_\text{xc}`$, since the Coulomb potential of the nuclei and the full
electron density cancels at large $`r`$. The exact $`v_\text{xc}`$
indeed decays as $`-1/r`$. An LDA or GGA potential depends on the
*local* density, which decays exponentially, so $`v_\text{xc}`$ decays
exponentially too: far from the molecule the outermost electrons are
bound too weakly, and their orbital energies come out too high. Inside
the molecule the shape of the potential is reasonable, which is why the
density, total energy differences and ΔSCF ionisation energies are good
while the orbital energies are all shifted. The cause is the
**self-interaction error**: in $`J`$ each electron repels its own
charge, and an approximate $`E_\text{xc}`$ cancels this only in part.
Exact exchange (HF) cancels it completely, hybrids by their fraction,
which is the trend of the previous figure.

The SVWN potential along the symmetry axis of water, going out from the
O atom away from the H atoms, can be evaluated directly. `eval_ao()`
gives the basis functions at the points, `eval_rho()` the density, and
libxc’s `eval_xc()` the energy density and the potential
$`v_\text{xc}(\mathbf r)`$ of an LDA:

``` r

bohr <- 0.52917721                              # Å per Bohr
r_A  <- seq(0.2, 8, by = 0.05)                  # distance from O (Å)
rho  <- density_points(neutral$SVWN, cbind(0, 0, 0.1173 + r_A))   # on the C2 axis
v_xc <- as.vector(dft$libxc$eval_xc("svwn", rho)[[2]][[1]])
homo_svwn <- props$homo_Eh[props$method == "SVWN"]
pot <- rbind(data.frame(r_A = r_A, value = v_xc, curve = "v_xc (SVWN)", rho = rho),
             data.frame(r_A = r_A, value = -bohr / r_A, curve = "−1/r (exact tail)", rho = rho))
plot_method_comparison(pot[pot$value >= -1.5, ], x = "r_A", y = "value", colour = "curve",
                       colors = c("v_xc (SVWN)" = method_cols[["SVWN"]], "−1/r (exact tail)" = "black"),
                       linetypes = c("v_xc (SVWN)" = "solid", "−1/r (exact tail)" = "dashed"),
                       point_size = 0, hover = "rho", digits = 4,
                       reference = data.frame(value = c(homo_svwn, -IE_exp / Eh_eV),
                                              label = c("ε(HOMO), SVWN", "−IE (experiment)"),
                                              linetype = "dotted"),
                       xlab = "distance from O along the symmetry axis (Å)",
                       ylab = "potential, energy (Eh)")
```

Figure 2.4: SVWN exchange-correlation potential along the symmetry axis
of water, away from the H atoms, with the exact −1/r tail, the SVWN HOMO
energy and −IE.

Close to the O atom the LDA potential is deep (the dashed $`-1/r`$ curve
is only the exact *tail*, not meant to hold there), but by 3 Å the LDA
potential has nearly vanished (-0.0100 Eh, against -0.176 Eh for
$`-1/r`$) and at 5 Å it is -4.1e-05 Eh. The SVWN HOMO lies near the top
of a potential well that is too shallow at its rim; the exact potential
would hold it deeper, at −IE. Functionals that restore the $`-1/r`$
tail, such as range-separated hybrids with full exact exchange at long
range (e.g. ωB97X, CAM-B3LYP in part), give much better HOMO energies;
they come back with the excited states of example 10.

### 2.6 Cost: what each rung of Jacob’s ladder adds

Water is too small to show differences in cost (every calculation above
takes a fraction of a second). For benzene in the same basis (264 basis
functions), the chunk below times each method from start to convergence,
and separately the three parts of one Fock (Kohn-Sham) matrix build on
the converged density: the Coulomb matrix $`\mathbf J`$, the Coulomb and
exchange matrices together ($`\mathbf J`$ and $`\mathbf K`$, needed by
HF and hybrids), and the grid part $`E_\text{xc}`$,
$`\mathbf V^\text{xc}`$. The last rows repeat HF, PBE and B3LYP with
**density fitting** (`density_fit()`: the four-index integrals are
approximated with an auxiliary basis). Times are wall-clock seconds on
the machine that rendered this page (4 threads); only the ratios carry
over to other machines. The chunk is cached (about 1.5 minutes).

``` r

ring <- (0:5) * pi / 3
benzene <- paste(c(sprintf("C %.5f %.5f 0", 1.39 * cos(ring), 1.39 * sin(ring)),
                   sprintf("H %.5f %.5f 0", 2.48 * cos(ring), 2.48 * sin(ring))),
                 collapse = "; ")
bz <- pyscf_M(atom = benzene, basis = basis, verbose = 0L)

time_method <- function(name, fit = FALSE) {
  xc <- functionals[[name]]
  mf <- if (xc == "HF") scf_RHF(bz) else { k <- dft_RKS(bz); k$xc <- xc; k }
  if (fit) mf <- mf$density_fit()
  total <- system.time(mf$kernel())[["elapsed"]]
  D <- mf$make_rdm1()
  data.frame(method = name, integrals = if (fit) "density fitting" else "conventional",
             energy_Eh = mf$e_tot, cycles = mf$cycles, total_s = total,
             J_s  = system.time(mf$get_j(dm = D))[["elapsed"]],
             JK_s = system.time(mf$get_jk(dm = D))[["elapsed"]],
             xc_s = if (xc == "HF") NA else
               system.time(mf[["_numint"]]$nr_rks(bz, mf$grids, xc, D))[["elapsed"]])
}
cost <- rbind(do.call(rbind, lapply(names(functionals), time_method)),
              do.call(rbind, lapply(c("HF", "PBE", "B3LYP"), time_method, fit = TRUE)))
c(basis_functions = bz$nao_nr())
```

    basis_functions
                264 

``` r

knitr::kable(cost, digits = c(0, 0, 6, 0, 1, 2, 2, 2), format.args = list(digits = 12))
```

| method | integrals       |   energy_Eh | cycles | total_s |  J_s | JK_s | xc_s |
|:-------|:----------------|------------:|-------:|--------:|-----:|-----:|-----:|
| HF     | conventional    | -230.779038 |      8 |    14.9 | 1.44 | 1.62 |   NA |
| SVWN   | conventional    | -230.179739 |      7 |    14.1 | 1.47 | 1.65 | 0.23 |
| PBE    | conventional    | -232.014465 |      7 |    14.8 | 1.46 | 1.70 | 0.30 |
| TPSS   | conventional    | -232.369658 |      7 |    17.8 | 1.54 | 1.67 | 1.00 |
| B3LYP  | conventional    | -232.333134 |      7 |    15.9 | 1.50 | 1.67 | 0.29 |
| PBE0   | conventional    | -232.040476 |      7 |    15.6 | 1.45 | 1.59 | 0.30 |
| HF     | density fitting | -230.778931 |      8 |     0.6 | 0.00 | 0.23 |   NA |
| PBE    | density fitting | -232.014525 |      7 |     3.1 | 0.09 | 0.38 | 0.31 |
| B3LYP  | density fitting | -232.333169 |      7 |     2.8 | 0.00 | 0.23 | 0.30 |

Table 2.4: Benzene (cc-pVTZ, 264 basis functions): energy, SCF cycles
and wall-clock times (s); J, JK and xc are the times of one Fock-matrix
part on the converged density.

``` r

plot_method_comparison(cost, y = "total_s", colour = "integrals", type = "bar",
                       colors = c(conventional = "#9ecae1", "density fitting" = "#08519c"),
                       hover = c("cycles", "J_s", "JK_s", "xc_s"),
                       ylab = "time to convergence (s)", digits = 3)
```

Figure 2.5: Time to SCF convergence for benzene (cc-pVTZ) with
conventional and density-fitted integrals; hover for the cycles and the
times of the Fock-matrix parts.

- **With conventional integrals all methods cost about the same** (14–18
  s). The two-electron integrals, recomputed in every cycle because they
  do not fit in memory, dominate, and PySCF computes $`\mathbf K`$
  together with $`\mathbf J`$ at little extra cost (one build: 1.46 s
  for $`\mathbf J`$ alone, 1.70 s with $`\mathbf K`$).
- **The grid part grows with the rung**: one evaluation takes 0.23 s for
  LDA, 0.30 s for PBE and 1.00 s for the meta-GGA TPSS, which needs the
  orbital gradients for $`\tau`$ as well. Meta-GGAs are also more
  sensitive to the grid (example 4).
- **Density fitting changes the balance.** The integral work almost
  disappears (HF 0.6 s instead of 15 s), and the grid becomes the main
  cost of a DFT calculation (PBE 3.1 s, B3LYP 2.8 s). The energy changes
  by at most 0.11 mEh, much less than the differences between the
  functionals. For much larger molecules the balance shifts again: with
  fitted Coulomb integrals, pure functionals scale better than HF and
  hybrids, whose exact exchange $`\mathbf K`$ remains the expensive
  part.

**Summary of the example.** Going up the ladder from LDA brings the
total energy and its exchange and correlation parts much closer to the
exact values, though not monotonically and not term by term; for
properties the ranking is not strict either: PBE is as good as the
hybrids for the dipole and the ΔSCF ionisation energy of water, at the
same cost. Kohn-Sham orbital energies, unlike HF’s, are not ionisation
energies for approximate functionals; energy differences (ΔSCF) are the
reliable route.

## 3 Hydrogen molecule: bond breaking in HF and DFT

### 3.1 One bond, two electrons, and the dissociation problem

H₂ is the simplest test of a method for chemical bonding. Near the
equilibrium distance both electrons share the bonding orbital
$`\sigma_g`$. When the bond is stretched, the exact wavefunction turns
into one electron on each atom, while a single restricted determinant
keeps both electrons in $`\sigma_g`$, which is half covalent (H–H) and
half ionic (H⁺H⁻ and H⁻H⁺) at every distance. On the HF page (example 6)
and on the post-HF page (example 2) this made the RHF energy rise far
above two H atoms. The correlation that a single determinant misses here
is **static** (or left-right) correlation: two configurations,
$`\sigma_g^2`$ and $`\sigma_u^2`$, become equally important.

Kohn-Sham DFT also uses one determinant, but it does not have to
describe the wavefunction, only the density, and the density of the
stretched molecule is just two H atom densities. In the exact theory a
restricted Kohn-Sham calculation would dissociate correctly; whether an
approximate functional does depends on its exchange-correlation hole.
For each functional the scan below runs two calculations:

- **restricted** (RHF, RKS): both electrons in the same spatial orbital,
  a pure singlet at every distance;
- **broken symmetry** (UHF, UKS): the $`\alpha`$ and $`\beta`$ orbitals
  may differ. The start is the restricted solution with the $`\alpha`$
  HOMO turned towards one atom and the $`\beta`$ HOMO towards the other,
  $`(\sigma_g \pm \sigma_u)/\sqrt2`$; where a lower, symmetry-broken
  solution exists the SCF finds it.

FCI in the same basis is the exact reference (for two electrons it is
the same as CCSD, post-HF page example 2). The basis is cc-pVTZ as on
the rest of the page.

``` r

h2_mol <- function(R, charge = 0L, spin = 0L, symmetry = FALSE)
  pyscf_M(atom = sprintf("H 0 0 0; H 0 0 %.6f", R), basis = basis,
          charge = charge, spin = spin, symmetry = symmetry, verbose = 0L)

mean_field <- function(mol, xc, unrestricted = FALSE) {
  if (xc == "HF") return(if (unrestricted) scf_UHF(mol) else scf_RHF(mol))
  k <- if (unrestricted) dft_UKS(mol) else dft_RKS(mol)
  k$xc <- xc
  k
}

# broken-symmetry start: alpha HOMO on one atom, beta HOMO on the other
broken_symmetry_dm <- function(restricted) {
  C <- restricted$mo_coeff
  n <- nrow(C)
  a <- (C[, 1] + C[, 2]) / sqrt(2)
  b <- (C[, 1] - C[, 2]) / sqrt(2)
  aperm(array(c(a %o% a, b %o% b), c(n, n, 2)), c(3, 1, 2))   # shape (2, n, n)
}

families <- c(HF = "HF", PBE = "pbe", B3LYP = "b3lyp")

scan_point <- function(R) {
  mol <- h2_mol(R)
  rows <- lapply(names(families), function(f) {
    r <- mean_field(mol, families[[f]]);        r$kernel()
    u <- mean_field(mol, families[[f]], TRUE);  u$kernel(dm0 = broken_symmetry_dm(r))
    data.frame(R = R, family = f,
               type = c("restricted", "broken symmetry"),
               energy_Eh = c(r$e_tot, u$e_tot),
               S2 = c(0, u$spin_square()[[1]]))
  })
  hf <- scf_RHF(mol); hf$kernel()
  e_fci <- fci$FCI(hf)$kernel()[[1]]
  rbind(do.call(rbind, rows),
        data.frame(R = R, family = names(families), type = "FCI",
                   energy_Eh = e_fci, S2 = 0))
}

# the H atom with each method: the dissociation limit is 2 E(H)
H_atom <- pyscf_M(atom = "H 0 0 0", basis = basis, spin = 1L, verbose = 0L)
E_H <- sapply(families, function(xc) { u <- mean_field(H_atom, xc, TRUE); u$kernel() })
E_H
```

            HF        PBE      B3LYP
    -0.4998098 -0.4996193 -0.5021563 

The scan itself (cached; about 17 s) keeps only numbers, since PySCF
objects cannot be restored from a cache:

``` r

R_grid <- c(seq(0.5, 2.5, by = 0.05), 2.75, 3, 3.5, 4, 5, 6)

t_scan <- system.time(scan <- do.call(rbind, lapply(R_grid, scan_point)))[["elapsed"]]
c(points = length(R_grid), seconds = t_scan)
```

     points seconds
     47.000  18.644 

`fci` is PySCF’s FCI module (`pyscf_import("fci")`), loaded in the setup
chunk. The H atom energies are the dissociation limits,
$`2E(\text{H})`$, for each method. HF is exact for one electron (within
the basis, −0.49981 Eh against the exact −0.5 Eh), and so is FCI. PBE is
close to it by a fortunate cancellation of errors, and B3LYP lies 2 mEh
below the exact −0.5 Eh.

### 3.2 The potential energy curves

One panel per method, each with its restricted and broken-symmetry
curves and the FCI curve.
[`plot_method_comparison()`](https://akihav-utu.github.io/Ouroboros/reference/plot_method_comparison.md)
draws curves when the x column is numeric; `scales = "fixed"` gives all
panels the same energy axis.

``` r

h2_cols <- c(FCI = "black", restricted = "#2166ac", "broken symmetry" = "#e6ab02")
plot_method_comparison(scan, x = "R", y = "energy_Eh", colour = "type",
                       panel = "family", scales = "fixed", point_size = 0,
                       reference = data.frame(family = names(families),
                                              value = 2 * E_H,
                                              label = "2 E(H), same method"),
                       colors = h2_cols, hover = "S2", digits = 6,
                       xlab = "H-H distance R (Å)", ylab = "E (Eh)", ncol = 3)
```

Figure 3.1: H₂ potential energy curves (cc-pVTZ): restricted,
broken-symmetry and FCI for each method; dashed lines: 2E(H) of the same
method.

The dashed lines are the dissociation limits $`2E(\text{H})`$ of each
method; hover for the values and $`\langle S^2\rangle`$.

### 3.3 Bond length and binding energy

Near equilibrium all three methods give the restricted solution. The
minimum is found with
[`optimize()`](https://rdrr.io/r/stats/optimize.html) on the restricted
energy, and the binding energy $`D_e`$ is measured from the method’s own
two H atoms:

``` r

R_e_exp <- 0.7414     # Å, experimental equilibrium bond length
D_e_exp <- 0.1745     # Eh (4.75 eV), experimental binding energy, without zero-point energy
energy_at <- function(R, xc) {
  mol <- h2_mol(R)
  if (xc == "FCI") { hf <- scf_RHF(mol); hf$kernel(); return(fci$FCI(hf)$kernel()[[1]]) }
  mf <- mean_field(mol, xc); mf$kernel()
}
eq <- do.call(rbind, lapply(c(names(families), "FCI"), function(m) {
  xc  <- if (m == "FCI") "FCI" else families[[m]]
  opt <- optimize(energy_at, c(0.6, 0.9), xc = xc, tol = 1e-5)
  e_atom <- if (m == "FCI") E_H[["HF"]] else E_H[[m]]
  data.frame(method = m, R_e_A = opt$minimum, E_min_Eh = opt$objective,
             D_e_Eh = 2 * e_atom - opt$objective)
}))
eq <- rbind(eq, data.frame(method = "experiment", R_e_A = R_e_exp,
                           E_min_Eh = NA, D_e_Eh = D_e_exp))
eq$D_e_eV <- eq$D_e_Eh * Eh_eV
knitr::kable(eq, digits = c(0, 4, 6, 4, 2), format.args = list(digits = 12))
```

| method     |  R_e_A |  E_min_Eh | D_e_Eh | D_e_eV |
|:-----------|-------:|----------:|-------:|-------:|
| HF         | 0.7344 | -1.132990 | 0.1334 |   3.63 |
| PBE        | 0.7508 | -1.166148 | 0.1669 |   4.54 |
| B3LYP      | 0.7429 | -1.179999 | 0.1757 |   4.78 |
| FCI        | 0.7426 | -1.172337 | 0.1727 |   4.70 |
| experiment | 0.7414 |        NA | 0.1745 |   4.75 |

Table 3.1: Equilibrium bond length and binding energy of H₂; D_e is
measured from each method’s own H atoms.

- **Bond length.** HF is too short (0.7344 Å), the usual result without
  correlation; FCI in this basis gives 0.7426 Å against the measured
  0.7414 Å. PBE is a little too long (0.7508 Å) and B3LYP between them
  (0.7429 Å).
- **Binding energy.** HF binds only 0.133 Eh, about 76 % of the measured
  value, because the molecule has correlation energy and the separated
  atoms (one electron each) have none. B3LYP is within 1.2 mEh of
  experiment and PBE 8 mEh below it; FCI in this basis is 1.8 mEh below,
  the remaining basis-set error. Near equilibrium the functionals
  describe the bond well with a single determinant, with the gradient
  correction alone (PBE) or with a share of exact exchange (B3LYP).

### 3.4 Dissociation: restricted error and broken symmetry

At large distance the curves separate. The restricted error is the
energy above the method’s own $`2E(\text{H})`$ at the largest distance;
the Coulson-Fischer point is the shortest distance of the scan where the
broken-symmetry solution lies below the restricted one:

``` r

R_far <- max(R_grid)
diss <- do.call(rbind, lapply(names(families), function(f) {
  s  <- scan[scan$family == f, ]
  r  <- s[s$type == "restricted", ]
  u  <- s[s$type == "broken symmetry", ]
  cf <- min(u$R[r$energy_Eh - u$energy_Eh > 1e-6])
  data.frame(method = f,
             restricted_error_mEh = 1000 * (r$energy_Eh[r$R == R_far] - 2 * E_H[[f]]),
             broken_symmetry_error_mEh = 1000 * (u$energy_Eh[u$R == R_far] - 2 * E_H[[f]]),
             S2_at_R_far = u$S2[u$R == R_far],
             Coulson_Fischer_A = cf)
}))
knitr::kable(diss, digits = c(0, 1, 2, 3, 2))
```

| method | restricted_error_mEh | broken_symmetry_error_mEh | S2_at_R_far | Coulson_Fischer_A |
|:---|---:|---:|---:|---:|
| HF | 242.7 | 0 | 1 | 1.25 |
| PBE | 82.3 | 0 | 1 | 1.65 |
| B3LYP | 100.3 | 0 | 1 | 1.50 |

Table 3.2: H₂ at the largest distance (6 Å): restricted and
broken-symmetry errors relative to 2E(H) (mEh), ⟨S²⟩, and the
Coulson-Fischer point (Å).

``` r

plot_method_comparison(scan[scan$type == "broken symmetry", ], x = "R", y = "S2",
                       colour = "family", colors = method_cols, point_size = 1.5,
                       reference = data.frame(value = c(0, 1),
                                              label = c("pure singlet", "1:1 singlet-triplet mixture")),
                       xlab = "H-H distance R (Å)", ylab = "⟨S²⟩, broken-symmetry solution")
```

Figure 3.2: ⟨S²⟩ of the broken-symmetry solutions of H₂; it leaves 0 at
the Coulson-Fischer point and approaches 1 (an equal singlet-triplet
mixture) at large distance.

- **Restricted.** At 6 Å RHF lies 243 mEh above two H atoms, RKS-PBE 82
  mEh and RKS-B3LYP 100 mEh. The functionals reduce the error to about a
  third (PBE) or two fifths (B3LYP), but do not remove it. The
  approximate exchange-correlation hole is built around each electron
  from the local density, so it partly includes the left-right
  correlation that HF lacks, but it cannot know that the two electrons
  sit on different atoms. B3LYP, with 20 % of HF exchange, is a little
  worse than PBE.
- **Broken symmetry.** UHF and UKS reach the right energy (0.00 mEh at
  most from $`2E(\text{H})`$), but at the price of the spin: the
  determinant is an equal mixture of singlet and triplet,
  $`\langle S^2\rangle \to 1`$. The Coulson-Fischer point, where the
  symmetry breaks, comes later with the functionals (1.65 Å for PBE,
  1.50 Å for B3LYP) than with HF (1.25 Å), again because the functionals
  already contain some static correlation. In the intermediate region,
  at 2.0 Å, UHF still lies 17 mEh and UKS-PBE 9 mEh above FCI, while
  UKS-B3LYP is practically on it (-0.04 mEh), partly by coincidence, as
  its H atom shows. In Kohn-Sham theory the $`\langle S^2\rangle`$ of
  the determinant is only an indicator: the determinant describes the
  density, not the wavefunction.

Where do the two spins go? The spin density $`\rho_\alpha - \rho_\beta`$
of the broken-symmetry solutions at 2.0 Å shows the $`\alpha`$ electron
(blue) on one atom and the $`\beta`$ electron (red) on the other. UHF
has separated them almost completely ($`\langle S^2\rangle`$ = 0.90),
UKS-PBE only in part (0.71); the buttons switch between the two:

``` r

mol_2 <- h2_mol(2.0)
bs_at_2 <- lapply(c(UHF = "HF", "UKS-PBE" = "pbe"), function(xc) {
  r <- mean_field(mol_2, xc);       r$kernel()
  u <- mean_field(mol_2, xc, TRUE); u$kernel(dm0 = broken_symmetry_dm(r))
  u
})
NGLVieweR_mole(bs_at_2$UHF) |>
  addDensity(bs_at_2$UHF, type = "spin", isolevel = 0.01, name = "UHF",
             nx = 40, ny = 40, nz = 40) |>
  addDensity(bs_at_2$`UKS-PBE`, type = "spin", isolevel = 0.01, name = "UKS-PBE",
             nx = 40, ny = 40, nz = 40) |>
  addVisibilityToggle("UHF", names = "UHF") |>
  addVisibilityToggle("UKS-PBE", names = "UKS-PBE", visible = FALSE)
```

Figure 3.3: Spin density ρα − ρβ of broken-symmetry H₂ at 2.0 Å (blue α
excess, red β excess, isolevel 0.01); the buttons switch between UHF and
UKS-PBE.

### 3.5 H₂⁺: one electron and the self-interaction error

With one electron there is no electron-electron interaction at all, and
HF is exact (within the basis): its Coulomb energy $`J`$, the electron
repelling its own charge, is cancelled exactly by its exchange energy.
An approximate functional cancels it only in part; what is left is the
**self-interaction error**. For the H atom the parts of the energy are,
from
[`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md)
(for HF the exchange-correlation column is the exact exchange):

``` r

h_runs <- lapply(c(HF = "HF", SVWN = "svwn", PBE = "pbe", B3LYP = "b3lyp"), function(xc) {
  u <- mean_field(H_atom, xc, TRUE); u$kernel(); u })
h_terms <- energy_decomposition(h_runs)
h_terms$self_interaction_mEh <- 1000 * (h_terms$J + h_terms$E_xc)
knitr::kable(h_terms[, c("method", "T", "V_ne", "J", "E_xc", "self_interaction_mEh", "E_total")],
             digits = c(0, 6, 6, 6, 6, 1, 6), row.names = FALSE, format.args = list(digits = 12))
```

| method |        T |      V_ne |        J |      E_xc | self_interaction_mEh |   E_total |
|:-------|---------:|----------:|---------:|----------:|---------------------:|----------:|
| HF     | 0.499787 | -0.999597 | 0.312534 | -0.312534 |                  0.0 | -0.499810 |
| SVWN   | 0.468524 | -0.967464 | 0.299728 | -0.279136 |                 20.6 | -0.478348 |
| PBE    | 0.496887 | -0.996248 | 0.308260 | -0.308518 |                 -0.3 | -0.499619 |
| B3LYP  | 0.498334 | -0.997826 | 0.309253 | -0.311918 |                 -2.7 | -0.502156 |

Table 3.3: Energy terms of the H atom (Eh); J + E_xc is the
self-interaction error (mEh), zero for exact exchange.

The residual $`J + E_\text{xc}`$ is 0.0 mEh for HF, 21 mEh for SVWN and
only -0.3 and -2.7 mEh for PBE and B3LYP. For the H atom the GGAs cancel
the self-interaction nearly exactly. The trouble starts when the
electron is shared between two atoms. In H₂⁺ (kept in its
$`D_{\infty h}`$ symmetry, `symmetry = TRUE`, so that the electron stays
shared equally) the exact curve goes to one H atom and a bare proton,
$`E = E(\text{H})`$:

``` r

R_plus <- c(0.6, 0.8, 1.0, 1.06, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
h2plus <- do.call(rbind, lapply(R_plus, function(R) {
  mol <- h2_mol(R, charge = 1L, spin = 1L, symmetry = TRUE)
  do.call(rbind, lapply(names(families), function(f) {
    u <- mean_field(mol, families[[f]], TRUE)
    data.frame(R = R, method = f, energy_Eh = u$kernel(), converged = u$converged)
  }))
}))
stopifnot(all(h2plus$converged))
plot_method_comparison(h2plus, x = "R", y = "energy_Eh", colour = "method",
                       colors = method_cols, point_size = 1.5,
                       reference = data.frame(value = E_H[["HF"]],
                                              label = "H + H+ (exact in this basis)"),
                       xlab = "H-H distance R (Å)", ylab = "E(H2+) (Eh)")
```

Figure 3.4: H₂⁺ potential energy curves with the electron kept
delocalised (D∞h symmetry); dashed line: the exact limit H + H⁺ in this
basis.

Near the equilibrium distance (1.06 Å) all three are close: HF -0.6022,
PBE -0.6089 and B3LYP -0.6098 Eh. With HF the curve then rises to the
exact limit, while PBE and B3LYP turn *down* again: at 10 Å PBE lies 93
mEh and B3LYP 78 mEh below the exact energy, and the error keeps growing
with the distance. A functional prefers half an electron on each of two
distant protons to one electron on one of them. This is the
**delocalisation error**.

### 3.6 Fractional electrons: why the error appears

The stretched H₂⁺ is, in effect, two H atoms with half an electron each,
so the question is what a functional does with a fraction of an
electron. For the exact functional, the energy of an atom with
$`0 \le N \le 1`$ electrons is a straight line between $`E(0) = 0`$ and
$`E(1) = E(\text{H})`$ (Perdew, Parr, Levy and Balduz, 1982): a
fractional charge is a statistical mixture of the integer states. For
one electron HF follows this line exactly. The PySCF calculation can be
given an occupation of $`N`$ in the 1s orbital by replacing its
occupation function `get_occ` with an R function:

``` r

np <- reticulate::import("numpy", convert = FALSE)
fractional_H <- function(xc, N) {
  ks <- mean_field(H_atom, xc, TRUE)
  ks$get_occ <- function(mo_energy = NULL, mo_coeff = NULL) {
    occ <- matrix(0, 2, H_atom$nao_nr())
    occ[1, 1] <- N                               # N alpha electrons in the lowest orbital
    np$array(occ)
  }
  e <- ks$kernel()
  c(energy = e, homo = as.vector(ks$mo_energy[1, 1]))
}
N_grid <- c(0.02, seq(0.05, 1, by = 0.05), 0.99)
frac <- do.call(rbind, lapply(c("PBE", "B3LYP"), function(f)
  do.call(rbind, lapply(N_grid, function(N) {
    r <- fractional_H(families[[f]], N)
    data.frame(N = N, method = f, energy_Eh = r[["energy"]], homo_Eh = r[["homo"]])
  }))))
# exact (HF for one electron): the straight line N E(H)
frac <- rbind(frac, data.frame(N = N_grid, method = "HF", energy_Eh = N_grid * E_H[["HF"]],
                               homo_Eh = E_H[["HF"]]))
frac$deviation_mEh <- 1000 * (frac$energy_Eh - frac$N * E_H[frac$method])
plot_method_comparison(frac[frac$N != 0.99, ], x = "N", y = "deviation_mEh",
                       colour = "method", colors = method_cols, point_size = 1.5,
                       hover = "energy_Eh", digits = 5,
                       xlab = "number of electrons N on the H atom",
                       ylab = "E(N) - N E(1) (mEh)")
```

Figure 3.5: Energy of an H atom with N electrons relative to the
straight line N·E(1) (mEh); the exact (HF) curve is zero.

The plot shows the deviation from the straight line through each
method’s own end points (zero for the exact line). PBE and B3LYP bend
*below* it: the curve is convex, and at $`N = \tfrac12`$ PBE lies 53 mEh
below the line. Two half electrons on two distant atoms then cost
$`2E(\tfrac12)`$ = -0.6062 Eh, which is the limit that the PBE curve of
H₂⁺ approaches at large distance (-0.5929 Eh at 10 Å). The same
convexity makes approximate functionals spread charge too widely in
molecules, transition states and charge-transfer complexes.

The curve also explains the HOMO energies of example 2. By Janak’s
theorem, a Kohn-Sham orbital energy is the slope of the energy with
respect to its occupation,
$`\varepsilon_\text{HOMO} = \partial E/\partial N`$. For the exact
straight line the slope is $`E(1) - E(0) = -\text{IE}`$, so the exact
HOMO energy equals minus the ionisation energy. For PBE the slope at
$`N = 1`$ is -0.2799 Eh (from the last two points) and the PBE HOMO of
the H atom -0.2776 Eh, both far above −IE = -0.4998 Eh: a convex
$`E(N)`$ has a shallow slope at integer $`N`$, so the HOMO is too high.

**Summary of the example.** Near equilibrium the functionals describe
the H–H bond much better than HF, B3LYP within about 1 mEh of the
measured binding energy. At large distance they fail in two opposite
ways, both from the locality of the approximate exchange-correlation
hole: a two-electron bond that is pulled apart stays too high in a
restricted calculation (missing static correlation), and a one-electron
bond goes too low (delocalisation error, convex $`E(N)`$).
Broken-symmetry UKS repairs the energy of H₂ at the price of a
spin-contaminated determinant; for H₂⁺ there is no such escape.

## 4 Water: the numerical integration grid

### 4.1 How the integration grid is built

HF needs only analytic integrals over Gaussian functions. The
exchange-correlation energy of a functional,
$`E_\text{xc} = \int f(\rho, \nabla\rho, \tau, \dots)\,d\mathbf r`$, has
no closed form and is computed as a weighted sum over grid points,
$`E_\text{xc} \approx \sum_g w_g\, f(\mathbf r_g)`$; so are the matrix
elements $`V^\text{xc}_{\mu\nu}`$. The grid is a second approximation in
a DFT calculation, next to the basis set, and has no counterpart in HF.

Molecular grids are built from atomic ones (A. D. Becke, 1988):

1.  **Partition of space.** Each atom $`A`$ gets a smooth weight
    function $`w_A(\mathbf r)`$, close to 1 near its nucleus and close
    to 0 near the others, with $`\sum_A w_A(\mathbf r) = 1`$ everywhere.
    The integral is split exactly into atomic parts,
    $`\int f\,d\mathbf r = \sum_A \int w_A f\,d\mathbf r`$; each part is
    sharply peaked at one nucleus and can be integrated in spherical
    coordinates around it. Becke’s cell functions are built from the
    distances to pairs of nuclei,
    $`\mu_{AB} = (|\mathbf r - \mathbf R_A| - |\mathbf r - \mathbf R_B|)/R_{AB}`$,
    smoothed by three iterations of
    $`f(\mu) = \tfrac32\mu - \tfrac12\mu^3`$.
2.  **Radial grid.** Along the distance from the nucleus a quadrature in
    $`r`$ that puts many points near the nucleus, where the density
    varies fastest, and spreads out the rest (PySCF’s default is the
    Treutler- Ahlrichs mapping of a Gauss-Chebyshev rule).
3.  **Angular grid.** On each sphere a Lebedev rule, which integrates
    spherical harmonics up to a given degree exactly with octahedral
    symmetry of the points.
4.  **Pruning.** Close to the nucleus and far from it the density is
    nearly spherical, so smaller angular grids suffice there (PySCF uses
    NWChem’s pruning scheme).

The point weight $`w_g`$ is the product of the radial weight (with
$`r^2`$), the angular weight and the Becke partition weight. PySCF’s
`grids$level` from 0 to 9 chooses the radial and the (largest) angular
grid per element; the default is 3:

``` r

gen_grid <- pyscf_import("dft.gen_grid")
grid_levels <- do.call(rbind, lapply(0:9, function(lv) {
  g <- dft_Grids(mol)
  g$level <- lv
  g$build()
  data.frame(level = lv,
             radial_O = gen_grid$`_default_rad`(8L, lv),
             angular_O = gen_grid$`_default_ang`(8L, lv),
             radial_H = gen_grid$`_default_rad`(1L, lv),
             angular_H = gen_grid$`_default_ang`(1L, lv),
             points = length(g$weights))
}))
knitr::kable(grid_levels)
```

| level | radial_O | angular_O | radial_H | angular_H | points |
|------:|---------:|----------:|---------:|----------:|-------:|
|     0 |       15 |        86 |       10 |        50 |   2328 |
|     1 |       40 |       194 |       30 |       110 |  10128 |
|     2 |       60 |       302 |       40 |       194 |  21952 |
|     3 |       75 |       302 |       50 |       302 |  33704 |
|     4 |       90 |       590 |       60 |       434 |  59680 |
|     5 |      105 |       770 |       70 |       590 |  90064 |
|     6 |      120 |       974 |       80 |       770 | 132384 |
|     7 |      135 |      1202 |       90 |       974 | 187064 |
|     8 |      150 |      1202 |      100 |      1202 | 233536 |
|     9 |      200 |      1454 |      200 |      1454 | 489832 |

Table 4.1: PySCF grid levels: radial and largest angular grid sizes for
O and H, and the number of grid points for water.

The number of points grows from a few thousand to half a million for
this three-atom molecule. The lowest levels are far smaller than the
plain product radial × angular × atoms because of the pruning.

### 4.2 The grid points in the molecular plane

The level-0 grid, the coarsest, shows the construction best. Water lies
in the $`yz`$ plane; the points with $`x = 0`$ are those of the Lebedev
rules that lie on the great circle in that plane. Each is coloured by
the atom whose atomic grid it belongs to, with the marker size growing
with the logarithm of $`|w_g|`$ (hover for the values):

``` r

g0 <- dft_Grids(mol)
g0$level <- 0L
invisible(g0$build())
pts <- data.frame(g0$coords * bohr, weight = as.vector(g0$weights),
                  atom = as.vector(g0$atm_idx))
names(pts)[1:3] <- c("x", "y", "z")
pts <- pts[pts$atom >= 0, ]                       # drop the padding points
pts$atom <- c("O", "H1", "H2")[pts$atom + 1]
plane <- pts[abs(pts$x) < 1e-6 & abs(pts$y) < 3 & abs(pts$z) < 3, ]
zero_weight <- sum(plane$weight == 0)              # points switched off by the partition
plane <- plane[plane$weight != 0, ]
log_w <- log10(abs(plane$weight))
plane$size <- 3 + 1.2 * (log_w - min(log_w))
c(points_total = nrow(pts), in_plane_shown = nrow(plane),
  in_plane_zero_weight = zero_weight, negative_weights = sum(pts$weight < 0))
```

            points_total       in_plane_shown in_plane_zero_weight
                    2326                  382                    4
        negative_weights
                     120 

``` r

atoms_A <- data.frame(atom = c("O", "H1", "H2"), y = c(0, 0.7572, -0.7572),
                      z = c(0.1173, -0.4692, -0.4692))
plot_ly(plane, x = ~y, y = ~z, color = ~atom,
        colors = c(O = "#d62728", H1 = "#1f77b4", H2 = "#2ca02c"),
        type = "scatter", mode = "markers",
        marker = list(size = ~size, opacity = 0.7,
                      line = list(width = ~ifelse(weight < 0, 1.5, 0), color = "black")),
        text = ~sprintf("grid of %s<br>y = %.2f, z = %.2f Å<br>w = %.3g", atom, y, z, weight),
        hoverinfo = "text") |>
  add_markers(data = atoms_A, x = ~y, y = ~z, inherit = FALSE, name = "nuclei",
              marker = list(size = 14, symbol = "x", color = "black"),
              text = ~atom, hoverinfo = "text") |>
  layout(xaxis = list(title = "y (Å)", scaleanchor = "y"), yaxis = list(title = "z (Å)"))
```

Figure 4.1: Level-0 integration grid of water: the points in the
molecular plane, coloured by the atom whose atomic grid they belong to,
with marker size growing with log\|w\|; black rims mark negative
weights, crosses the nuclei.

Around each nucleus the points form radial shells, dense close to the
nucleus and sparse further out. Between the atoms the shells of one atom
fade out (small markers): there the Becke weight hands the integration
over to the neighbour. Where it has fallen to exactly zero the points
drop out (4 of them in this plane are not drawn). Some points have
**negative weights** (black rims; 120 of the 2326 points of this grid).
In this grid they come from the 74-point Lebedev rule used for some of
the pruned shells, the only rule among the small ones (6 to 86 points)
with negative weights. That is harmless: the rule still integrates the
spherical harmonics it is built for exactly.

### 4.3 Convergence of the energy with the grid

The same water molecule with each grid level and four functionals: PBE
and B3LYP as before, the meta-GGA TPSS, and the meta-GGA SCAN (2015),
known for its sensitivity to the grid. The reference for each functional
is level 9. The electron count $`N = \sum_g w_g\,\rho(\mathbf r_g)`$ is
a simple check of the integration (the exact value is 10). The chunk is
cached (about 15 s).

``` r

grid_xc <- c(PBE = "pbe", B3LYP = "b3lyp", TPSS = "tpss", SCAN = "scan")
grid_runs <- do.call(rbind, lapply(0:9, function(lv) {
  do.call(rbind, lapply(names(grid_xc), function(f) {
    ks <- dft_RKS(mol)
    ks$xc <- grid_xc[[f]]
    ks$grids$level <- lv
    seconds <- system.time(e <- ks$kernel())[["elapsed"]]
    n_el <- ks[["_numint"]]$nr_rks(mol, ks$grids, ks$xc, ks$make_rdm1())[[1]]
    data.frame(level = lv, functional = f, points = length(ks$grids$weights),
               energy_Eh = e, electrons = n_el, seconds = seconds, cycles = ks$cycles)
  }))
}))
```

``` r

ref9 <- with(grid_runs[grid_runs$level == 9, ], setNames(energy_Eh, functional))
grid_runs$error_Eh <- abs(grid_runs$energy_Eh - ref9[grid_runs$functional])
grid_runs$electron_error <- abs(grid_runs$electrons - 10)
plot_method_comparison(grid_runs[grid_runs$level < 9, ], x = "level", y = "error_Eh",
                       colour = "functional", colors = method_cols,
                       y_log = TRUE, point_size = 2,
                       reference = data.frame(value = c(1.6e-3, 1e-6),
                                              label = c("1 kcal/mol", "1 µEh")),
                       hover = c("points", "energy_Eh", "electron_error"), digits = 4,
                       xlab = "grid level", ylab = "|E(level) - E(level 9)| (Eh)")
```

Figure 4.2: Error of the total energy of water against grid level 9 (log
scale); dashed lines: 1 kcal/mol and 1 µEh.

The dashed lines mark 1 kcal/mol (1.6 mEh, the usual “chemical
accuracy”) and 1 µEh. Hover for the number of points and the error in
the electron count.

- At level 0 every functional is off by more than 1 kcal/mol (PBE 8.1
  mEh, SCAN 23 mEh), and the grid integrates 10.0063 electrons instead
  of 10.
- PBE and B3LYP converge quickly: at the default level 3 their error is
  0.3 and 0.2 µEh. The meta-GGA TPSS is close behind (0.5 µEh).
- SCAN is different. At level 3 it is still 0.88 mEh from level 9, and
  from level 5 to level 9 it moves up and down within 0.05 mEh without
  settling. Its enhancement factor depends steeply on the meta-GGA
  variable $`\tau`$ in regions of small density, so the integrand has
  sharp features that need very fine grids (the later r²SCAN functional
  was designed to remove them).

The cost grows with the number of points. For PBE and the meta-GGA TPSS
the SCF time on each grid:

``` r

cost_grid <- reshape(grid_runs[grid_runs$functional %in% c("PBE", "TPSS"),
                               c("level", "points", "functional", "seconds")],
                     idvar = c("level", "points"), timevar = "functional",
                     direction = "wide")
names(cost_grid) <- sub("seconds.", "seconds_", names(cost_grid), fixed = TRUE)
knitr::kable(cost_grid, digits = 2, row.names = FALSE)
```

| level | points | seconds_PBE | seconds_TPSS |
|------:|-------:|------------:|-------------:|
|     0 |   2328 |        0.08 |         0.07 |
|     1 |  10128 |        0.08 |         0.12 |
|     2 |  21952 |        0.13 |         0.19 |
|     3 |  33704 |        0.17 |         0.27 |
|     4 |  59680 |        0.25 |         0.41 |
|     5 |  90064 |        0.32 |         0.64 |
|     6 | 132384 |        0.47 |         0.89 |
|     7 | 187064 |        0.63 |         1.13 |
|     8 | 233536 |        0.77 |         1.52 |
|     9 | 489832 |        1.55 |         3.03 |

Table 4.2: SCF wall-clock time (s) of PBE and TPSS on each grid level
(water, cc-pVTZ).

For water in cc-pVTZ the times stay small. They grow more slowly than
the number of points, since part of each SCF cycle (the integrals) does
not depend on the grid: from level 3 to level 9 the grid grows 15 times
and the PBE time about 9 times. In large molecules, where the grid
dominates the cost of a density-fitted calculation (example 2), the
choice of level matters directly for the run time.

### 4.4 The grid breaks rotational invariance

An energy should not depend on how a molecule is oriented in space. HF
energies do not, since the integrals are analytic. The grid, however, is
attached to the atoms with a fixed orientation of its Lebedev points
relative to the coordinate axes, so rotating the molecule moves it
against the grid. Eight random orientations of water at four grid levels
(cached, about 15 s):

``` r

set.seed(2024)
random_rotation <- function() qr.Q(qr(matrix(rnorm(9), 3)))
xyz0 <- matrix(c(0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692), 3, byrow = TRUE)
rotations <- replicate(8, random_rotation(), simplify = FALSE)
rotated_water <- function(Q) {
  y <- xyz0 %*% Q
  paste(sprintf("%s %.8f %.8f %.8f", c("O", "H", "H"), y[, 1], y[, 2], y[, 3]),
        collapse = "; ")
}
rot <- do.call(rbind, lapply(c(0L, 1L, 3L, 5L), function(lv) {
  do.call(rbind, lapply(c("HF", "PBE", "SCAN"), function(f) {
    e <- sapply(rotations, function(Q) {
      m  <- pyscf_M(atom = rotated_water(Q), basis = basis, verbose = 0L)
      mf <- if (f == "HF") scf_RHF(m) else { k <- dft_RKS(m); k$xc <- tolower(f); k$grids$level <- lv; k }
      mf$kernel()
    })
    data.frame(level = lv, method = f, spread_mEh = 1000 * diff(range(e)))
  }))
}))
```

``` r

rot_wide <- reshape(rot, idvar = "level", timevar = "method", direction = "wide")
names(rot_wide) <- sub("spread_mEh.", "spread_mEh_", names(rot_wide), fixed = TRUE)
knitr::kable(rot_wide, digits = 4, row.names = FALSE)
```

| level | spread_mEh_HF | spread_mEh_PBE | spread_mEh_SCAN |
|------:|--------------:|---------------:|----------------:|
|     0 |             0 |         0.4413 |          0.4043 |
|     1 |             0 |         0.0372 |          0.0409 |
|     3 |             0 |         0.0016 |          0.0048 |
|     5 |             0 |         0.0000 |          0.0006 |

Table 4.3: Spread of the total energy of water (mEh) over eight random
orientations, per grid level and method.

The table gives the spread (largest minus smallest energy) over the
eight orientations. HF does not change at all (7.3e-07 mEh, the SCF
convergence). For PBE the spread is 0.44 mEh on the level-0 grid and
0.0016 mEh at level 3; SCAN varies more (0.0048 mEh at level 3). In a
geometry optimisation or a frequency calculation this shows up as small
spurious forces and noise; for weak interactions or small conformational
energies, which can be a fraction of a mEh, it can matter.

**Summary of the example.** The integration grid is part of the model
chemistry of a DFT calculation and should be reported with the
functional and basis. PySCF’s default (level 3) is adequate for energies
with GGAs and hybrids, and for TPSS; SCAN and similar meta-GGAs need
finer grids, and so do properties that depend on the shape of the energy
surface (geometries, frequencies, weak interactions). A simple check is
to repeat the calculation one or two levels higher.

## 5 Water: the electron density

### 5.1 The density as the central quantity

The Hohenberg-Kohn theorem makes the ground-state density
$`\rho(\mathbf r)`$ the variable of DFT, and the Kohn-Sham determinant
is built so that its density $`\rho = 2\sum_i |\phi_i|^2`$ is the true
one. With the exact functional the Kohn-Sham density *would be* the
exact density. An approximate functional gives an approximate density,
and comparing it with an accurate reference tests the functional
directly, not only through energies, where errors may cancel. The
density of HF, on the other hand, lacks correlation by construction.

The reference here is the CCSD density of water in the same basis, all
electrons correlated. PySCF’s `make_rdm1()` of a CCSD object gives the
one-particle density matrix in the basis of the HF orbitals (the
*unrelaxed* CCSD density, without the orbital-response terms of a CCSD
gradient);
$`\mathbf D = \mathbf C\,\boldsymbol\gamma\,\mathbf C^\mathsf T`$ turns
it into the AO basis. Besides HF, PBE and B3LYP, the comparison includes
the other functionals of example 2 and SCAN. Every DFT calculation uses
grid level 5 ([Table 4.1](#tbl-grid-levels)), so that the grid of
example 4 does not blur the comparison.

``` r

cc <- pyscf_import("cc")
hf_w <- scf_RHF(mol)
invisible(hf_w$kernel())
ccsd_w <- cc$CCSD(hf_w)
invisible(ccsd_w$kernel())
D_ccsd <- hf_w$mo_coeff %*% ccsd_w$make_rdm1() %*% t(hf_w$mo_coeff)

density_xc <- c(SVWN = "svwn", PBE = "pbe", TPSS = "tpss", SCAN = "scan",
                B3LYP = "b3lyp", PBE0 = "pbe0")
dens_mf <- c(list(HF = hf_w), lapply(density_xc, function(xc) {
  ks <- dft_RKS(mol)
  ks$xc <- xc
  ks$grids$level <- 5L
  ks$kernel()
  ks
}))
D_methods <- lapply(dens_mf, function(m) m$make_rdm1())
c(E_CCSD = ccsd_w$e_tot, E_corr_CCSD = ccsd_w$e_corr)
```

         E_CCSD E_corr_CCSD
    -76.3379935  -0.2808661 

### 5.2 How far is each density from the reference?

Two numbers summarise a density error. The integral
$`\tfrac12\int|\rho - \rho_\text{CCSD}|\,d\mathbf r`$ is the number of
electrons that sit in the wrong place: the density gained in one region,
which equals the density lost elsewhere since both integrate to 10. The
second moment $`\langle r^2\rangle = \int \rho\, r^2 d\mathbf r`$ (about
the O nucleus) tells whether the density is too compact (negative
difference) or too diffuse (positive). Both integrals use a fine grid
(level 5) and PySCF’s `eval_ao()`/`eval_rho()`:

``` r

grid5 <- density_points(mol, dm = D_ccsd, grid_level = 5)   # level-5 grid, CCSD density
w5  <- grid5$weight
r2  <- (grid5$x^2 + grid5$y^2 + (grid5$z - 0.1173)^2) / bohr^2   # Bohr², from O
rho_on_grid <- function(D) density_points(mol, as.matrix(grid5[c("x", "y", "z")]), dm = D)
rho_ref <- grid5$density

dens_err <- do.call(rbind, lapply(names(D_methods), function(m) {
  d <- rho_on_grid(D_methods[[m]]) - rho_ref
  data.frame(method = m,
             displaced_electrons = 0.5 * sum(w5 * abs(d)),
             r2_minus_CCSD = sum(w5 * d * r2),
             electrons = sum(w5 * (d + rho_ref)))
}))
c(electrons_CCSD = sum(w5 * rho_ref), r2_CCSD_bohr2 = sum(w5 * rho_ref * r2))
```

    electrons_CCSD  r2_CCSD_bohr2
          10.00000       19.45192 

``` r

knitr::kable(dens_err, digits = c(0, 4, 4, 6), row.names = FALSE)
```

| method | displaced_electrons | r2_minus_CCSD | electrons |
|:-------|--------------------:|--------------:|----------:|
| HF     |              0.0602 |       -0.2365 |        10 |
| SVWN   |              0.0591 |        0.1768 |        10 |
| PBE    |              0.0361 |        0.1127 |        10 |
| TPSS   |              0.0335 |        0.0406 |        10 |
| SCAN   |              0.0228 |       -0.0625 |        10 |
| B3LYP  |              0.0351 |        0.0447 |        10 |
| PBE0   |              0.0169 |       -0.0488 |        10 |

Table 5.1: Density of water against CCSD (cc-pVTZ): electrons displaced,
½∫\|ρ − ρ(CCSD)\|, the difference in the second moment ⟨r²⟩ about O
(Bohr²), and the integrated electron count.

``` r

dens_long <- rbind(
  data.frame(method = dens_err$method, measure = "electrons displaced (×1000)",
             value = 1000 * dens_err$displaced_electrons),
  data.frame(method = dens_err$method, measure = "⟨r²⟩ − ⟨r²⟩(CCSD) (Bohr²)",
             value = dens_err$r2_minus_CCSD))
plot_method_comparison(dens_long, panel = "measure", type = "bar",
                       colors = method_cols, ylab = NULL, ncol = 2,
                       reference = data.frame(measure = "⟨r²⟩ − ⟨r²⟩(CCSD) (Bohr²)",
                                              value = 0, label = "CCSD"),
                       digits = 4)
```

Figure 5.1: Density errors of water against CCSD: electrons displaced
(left) and the second moment ⟨r²⟩ relative to CCSD (right; negative =
too compact, positive = too diffuse).

- **HF** places 0.060 electrons wrongly, and its density is too compact
  (⟨r²⟩ -0.24 Bohr²). Without correlation the electrons stay too close
  to the O atom, the same picture as the too large dipole moment of
  example 2.
- **LDA and GGA** densities are too diffuse (SVWN +0.18, PBE +0.11
  Bohr²). This is the self-interaction error of example 3: the
  exchange-correlation potential is too shallow far out (example 2), so
  the outer density is bound too weakly and spreads. SVWN is hardly
  better than HF overall (0.059 electrons), PBE much better (0.036).
- **Exact exchange pulls the density back.** B3LYP (0.035) is only a
  little better than PBE, but PBE0, with 25 % exact exchange and
  non-empirical parts, has the most accurate density (0.017 electrons,
  ⟨r²⟩ -0.05 Bohr²). Among the meta-GGAs, SCAN (0.023) is clearly better
  than TPSS (0.034).
- The ranking is not that of the total energies: B3LYP and TPSS have
  total energies closest to the exact one (example 2), but not the best
  densities. A functional fitted to energies can give good energies with
  a poorer density; M. G. Medvedev and co-workers (Science, 2017) found
  this for many recent empirical functionals.

### 5.3 Where the densities differ

The difference densities $`\rho_\text{method} - \rho_\text{CCSD}`$ on a
3D grid come from
[`density_difference()`](https://akihav-utu.github.io/Ouroboros/reference/density_difference.md):
with the CCSD density matrix as `dm` and the method’s result as the part
to subtract, it returns $`\rho(\text{dm}) - \rho(\text{part})`$ as a
cube, which
[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md)
draws as two isosurfaces (red: CCSD has more density than the method,
i.e. the method lacks it; blue: the method has too much). The buttons
switch between HF, PBE and B3LYP:

``` r

view_methods <- c("HF", "PBE", "B3LYP")
dd <- lapply(setNames(view_methods, view_methods), function(m)
  density_difference(hf_w, parts = list(dens_mf[[m]]), dm = D_ccsd,
                     nx = 50, ny = 50, nz = 50))
v <- NGLVieweR_mole(hf_w)
for (m in view_methods)
  v <- addCube(v, dd[[m]], isolevel = 0.003, sign = "both", color = c("red", "blue"),
               opacity = 0.6, name = m)
for (m in view_methods)
  v <- addVisibilityToggle(v, m, names = m, visible = m == "HF")
v
```

Figure 5.2: Density errors ρ(CCSD) − ρ(method) of water (isolevel ±0.003
e/Bohr³): red where the method has too little density, blue where it has
too much. The buttons switch between HF, PBE and B3LYP.

The same information in numbers: the grid points of the fine grid are
sorted into regions by their distance from the nuclei, and the density
error $`\rho_\text{method} - \rho_\text{CCSD}`$ is integrated over each
region (in electrons; the five regions add up to zero):

``` r

X5 <- as.matrix(grid5[c("x", "y", "z")])          # Å
d_from <- function(P) sqrt(rowSums(sweep(X5, 2, P)^2))
d_O <- d_from(c(0, 0, 0.1173))
d_H <- pmin(d_from(c(0, 0.7572, -0.4692)), d_from(c(0, -0.7572, -0.4692)))
region <- ifelse(d_O < 0.25, "O core", ifelse(d_H < 0.35, "H atoms",
          ifelse(d_O < 0.7, "O valence shell", ifelse(d_O < 1.5, "rest of molecule", "outer region"))))
region <- factor(region, levels = c("O core", "O valence shell", "H atoms",
                                    "rest of molecule", "outer region"))
regions <- sapply(view_methods, function(m)
  tapply(w5 * (rho_on_grid(D_methods[[m]]) - rho_ref), region, sum))
knitr::kable(data.frame(region = rownames(regions), regions, check.names = FALSE),
             digits = 4, row.names = FALSE)
```

| region           |      HF |     PBE |   B3LYP |
|:-----------------|--------:|--------:|--------:|
| O core           | -0.0097 |  0.0059 |  0.0075 |
| O valence shell  |  0.0196 | -0.0025 |  0.0043 |
| H atoms          | -0.0001 |  0.0048 |  0.0037 |
| rest of molecule |  0.0076 | -0.0183 | -0.0223 |
| outer region     | -0.0174 |  0.0100 |  0.0067 |

Table 5.2: Density error ρ(method) − ρ(CCSD) of water integrated over
regions (electrons): the O core (\< 0.25 Å from O), the O valence shell
(0.25–0.7 Å), the H atoms (\< 0.35 Å), the rest of the molecule (up to
1.5 Å from O) and the outer region.

- **HF** has too much density in the valence shell of the O atom
  (+0.020 e) and too little in the outer region (-0.017 e) and in the O
  core (-0.010 e): the electrons are held too tightly around the O atom,
  the compact density of the second moment.
- **PBE and B3LYP** err the other way: too little density at
  intermediate distances, in the rest of the molecule (-0.018 and -0.022
  e), and a little too much far out (+0.010 and +0.007 e), at the H
  atoms and in the O core.

In the 3D view, red surfaces mark where a method has too little density
and blue where it has too much; rotate it to see the lone-pair region
above and below the molecular plane.

The same differences along two lines through the O atom give the
numbers. One line follows the O–H bond out past the H atom, the other
the symmetry axis away from the H atoms, into the lone-pair region:

``` r

O_b  <- c(0, 0, 0.1173) / bohr
H_b  <- c(0, 0.7572, -0.4692) / bohr
u_OH <- (H_b - O_b) / sqrt(sum((H_b - O_b)^2))
s_A  <- seq(0.05, 2.5, by = 0.025)                 # distance from O (Å)
lines_pts <- list("along the O–H bond" = u_OH,
                  "along the axis, away from H" = c(0, 0, 1))
profiles <- do.call(rbind, lapply(names(lines_pts), function(dir) {
  pts <- t(sapply(s_A, function(s) O_b + s / bohr * lines_pts[[dir]]))
  ref <- density_points(mol, pts * bohr, dm = D_ccsd)
  do.call(rbind, lapply(view_methods, function(m)
    data.frame(direction = dir, distance_A = s_A, method = m,
               delta_rho = density_points(mol, pts * bohr, dm = D_methods[[m]]) - ref,
               rho_CCSD = ref)))
}))
plot_method_comparison(profiles, x = "distance_A", y = "delta_rho", colour = "method",
                       panel = "direction", scales = "fixed", point_size = 0,
                       colors = method_cols, hover = "rho_CCSD", digits = 4,
                       reference = data.frame(value = 0, label = "CCSD"),
                       xlab = "distance from the O nucleus (Å)",
                       ylab = "ρ − ρ(CCSD) (e/Bohr³)", ncol = 2)
```

Figure 5.3: Density error ρ(method) − ρ(CCSD) along the O–H bond (left;
the H atom is at 0.96 Å) and along the symmetry axis away from the H
atoms (right), from 0.05 Å from the O nucleus outwards.

Close to the O nucleus the errors are largest in absolute terms, but so
is the density: at 0.05 Å from O, where the CCSD density is 69.8
e/Bohr³, the errors are +0.03305 (+0.0 %) for HF, -0.17157 (-0.2 %) for
PBE and -0.14414 (-0.2 %) for B3LYP. At the H nucleus (0.96 Å; CCSD
density 0.419 e/Bohr³) HF has too little density, -0.00558 (-1.3 %),
while PBE and B3LYP have too much, by more: +0.01135 (+2.7 %) and
+0.00936 (+2.2 %). This is the local picture behind the region table:
the functionals put slightly too much density on the H atoms and too
little between the atoms. At 1.5 Å along the axis away from the H atoms,
in the outer lone-pair region, the errors are -0.00008 (-2.2 %) (HF),
+0.00005 (+1.5 %) (PBE) and +0.00008 (+2.1 %) (B3LYP) e/Bohr³. All three
densities are thus within a few per cent of the reference; the
differences show what correlation and the approximations do to the shape
of the electron cloud.

**Summary of the example.** HF densities are too compact, LDA and GGA
densities too diffuse, and exact exchange in a hybrid moves the density
back towards the correlated reference; PBE0 and SCAN give the most
accurate densities here. Good total energies do not guarantee good
densities, so the density is an independent test of a functional.

## 6 Water: geometry optimisation and vibrations

### 6.1 Optimising a geometry

The equilibrium structure is the minimum of the energy $`E(\mathbf R)`$
with respect to the nuclear positions $`\mathbf R`$. Optimisers follow
the nuclear gradient $`\partial E/\partial \mathbf R`$, computed
analytically for HF, DFT and MP2. The gradient is the force on the
nuclei, with sign reversed. A quasi-Newton step uses an approximate
Hessian (second derivatives) that is updated from the gradients of
earlier steps. geomeTRIC, used through
[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
as on the HF page (example 5 there), takes these steps in internal
coordinates (bonds, angles), in which the energy surface is nearly
quadratic. The optimisation stops when the gradient and the last step
are small enough.

The reference is the experimental **equilibrium** structure of water,
$`r_e`$ = 0.9578 Å and $`\theta_e`$ = 104.48°. It is derived from the
rotational spectrum with a correction for the zero-point vibration, and
it is the quantity a calculation at the energy minimum predicts. Every
optimisation here starts from the same distorted structure (O–H 1.00 Å,
H–O–H 110°). Besides HF, PBE and B3LYP it includes the other functionals
of the page, r²SCAN (a regularised SCAN, see example 4) and MP2 as a
correlated wavefunction reference. The DFT calculations use grid level 4
([Table 4.1](#tbl-grid-levels)). The chunk is cached and keeps only
numbers and frames (about 20 s).

``` r

mp <- pyscf_import("mp")
start_water <- function(r = 1.00, theta = 110) {
  a <- theta / 2 * pi / 180
  sprintf("O 0 0 0; H 0 %.6f %.6f; H 0 %.6f %.6f",
          r * sin(a), -r * cos(a), -r * sin(a), -r * cos(a))
}
water_geometry <- function(frame) {                     # O-H length (mean) and angle
  g <- internal_coordinates(frame, bonds = list(c(1, 2), c(1, 3)),
                            angles = list(theta = c(2, 1, 3)))
  c(r = mean(g[1:2]), theta = g[["theta"]])
}
opt_methods <- c(HF = "HF", SVWN = "svwn", PBE = "pbe", TPSS = "tpss",
                 "r²SCAN" = "r2scan", B3LYP = "b3lyp", PBE0 = "pbe0", MP2 = "MP2")
optimise <- function(name, xc = opt_methods[[name]], level = 4L, ...) {
  mol0 <- pyscf_M(atom = start_water(), basis = basis, verbose = 0L)
  target <- if (xc %in% c("HF", "MP2")) scf_RHF(mol0) else {
    k <- dft_RKS(mol0); k$xc <- xc; k$grids$level <- level; k }
  if (xc == "MP2") { target$kernel(); target <- mp$MP2(target) }
  seconds <- system.time(run <- suppressWarnings(geomopt_trajectory(target, ...)))[["elapsed"]]
  last <- run$frames[[length(run$frames)]]
  list(frames = run$frames, energy = run$energy, gradient = run$gradient,
       converged = run$converged, seconds = seconds,
       geometry = water_geometry(last), xyz = last)
}
# The MP2 gradient solves its response equations iteratively and prints
# harmless notes ("Krylov solver reached subspace convergence ...") directly
# to the console; the chunk's printed output is therefore hidden.
opts <- lapply(setNames(names(opt_methods), names(opt_methods)), optimise)
```

``` r

r_e_exp <- 0.9578; theta_e_exp <- 104.48
geo_tab <- do.call(rbind, lapply(names(opts), function(m) {
  o <- opts[[m]]
  data.frame(method = m, converged = o$converged, steps = length(o$energy),
             r_OH_A = o$geometry[["r"]], theta_deg = o$geometry[["theta"]],
             dr_mA = 1000 * (o$geometry[["r"]] - r_e_exp),
             dtheta_deg = o$geometry[["theta"]] - theta_e_exp,
             energy_Eh = tail(o$energy, 1))
}))
knitr::kable(geo_tab, digits = c(0, 0, 0, 4, 2, 1, 2, 6), row.names = FALSE,
             format.args = list(digits = 12))
```

| method | converged | steps | r_OH_A | theta_deg | dr_mA | dtheta_deg |  energy_Eh |
|:-------|:----------|------:|-------:|----------:|------:|-----------:|-----------:|
| HF     | TRUE      |     5 | 0.9406 |    106.00 | -17.2 |       1.52 | -76.057770 |
| SVWN   | TRUE      |     4 | 0.9706 |    104.34 |  12.8 |      -0.14 | -75.898655 |
| PBE    | TRUE      |     4 | 0.9697 |    103.52 |  11.9 |      -0.96 | -76.373102 |
| TPSS   | TRUE      |     4 | 0.9682 |    103.72 |  10.4 |      -0.76 | -76.460408 |
| r²SCAN | TRUE      |     4 | 0.9611 |    103.86 |   3.3 |      -0.62 | -76.417401 |
| B3LYP  | TRUE      |     4 | 0.9614 |    104.52 |   3.6 |       0.04 | -76.459841 |
| PBE0   | TRUE      |     4 | 0.9583 |    104.37 |   0.5 |      -0.11 | -76.374397 |
| MP2    | TRUE      |     5 | 0.9575 |    103.66 |  -0.3 |      -0.82 | -76.332261 |

Table 6.1: Optimised structure of water (cc-pVTZ; DFT on grid level 4)
from the start O–H 1.00 Å, H–O–H 110°: number of steps, O–H bond length,
H–O–H angle, their deviations from the experimental equilibrium
structure, and the final energy.

``` r

geo_long <- rbind(
  data.frame(method = geo_tab$method, quantity = "O–H bond length (Å)", value = geo_tab$r_OH_A),
  data.frame(method = geo_tab$method, quantity = "H–O–H angle (°)", value = geo_tab$theta_deg))
plot_method_comparison(geo_long, panel = "quantity", ncol = 2, ylab = NULL, digits = 5,
                       colors = method_cols,
                       reference = data.frame(quantity = c("O–H bond length (Å)", "H–O–H angle (°)"),
                                              value = c(r_e_exp, theta_e_exp),
                                              label = "experiment (equilibrium)"))
```

Figure 6.1: Optimised O–H bond length and H–O–H angle of water for each
method; dashed lines: the experimental equilibrium structure (0.9578 Å,
104.48°).

- **HF** bonds are too short (0.9406 Å, -17 mÅ) and the angle too wide
  (106.0°), the usual HF pattern: without correlation the bonding
  orbitals are too compact (example 5) and the bond too stiff.
- **LDA and GGA** bonds are too long: SVWN +13 mÅ, PBE +12 mÅ, and the
  PBE angle 1.0° too small. The meta-GGAs are a little better (TPSS +10,
  r²SCAN +3 mÅ).
- **Hybrids** lie between HF and the GGAs, as their exact exchange
  suggests: B3LYP +3.6 mÅ and +0.04°, PBE0 +0.5 mÅ and -0.11°, both
  within a few mÅ and a few tenths of a degree of experiment. MP2 has
  the best bond length (-0.3 mÅ) but a less accurate angle (-0.82°) than
  the two hybrids.
- All optimisations converge in 4 to 5 steps; the DFT ones cost about
  the same as HF (1.7 s for PBE, 1.6 s for HF).

[`plot_geomopt_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_geomopt_history.md)
shows how the energy and the gradient fall during the optimisation, here
for HF, PBE and B3LYP. With `reference = "each"` each run’s energy is
measured from its own minimum, since the total energies of different
methods are far apart:

``` r

plot_geomopt_history(opts[c("HF", "PBE", "B3LYP")], reference = "each")
```

Figure 6.2: Optimisation history of water from the distorted start:
energy above the lowest energy reached (top) and the norm of the nuclear
gradient (bottom) per step, for HF, PBE and B3LYP.

### 6.2 SCAN and the grid response of the gradient

In a DFT calculation the integration grid is attached to the atoms
(example 4), so it moves when the atoms move. The exact derivative of
the DFT energy therefore contains terms from the motion of the grid
points and their weights, the **grid response**. PySCF leaves these out
by default, which is a good approximation for most functionals on
reasonable grids. For SCAN it is not. The derivative of the energy with
respect to the $`z`$ coordinate of the O atom, from the analytic
gradient without and with grid response, and from a central finite
difference of the energy (cached, about 20 s):

``` r

dE_dz_O <- function(xc, level, h = 1e-3) {
  geo <- function(z) sprintf("O 0 0 %.8f; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692", z)
  ks_at <- function(z) {
    k <- dft_RKS(pyscf_M(atom = geo(z), basis = basis, verbose = 0L))
    k$xc <- xc; k$grids$level <- level; k$conv_tol <- 1e-12
    k$kernel(); k
  }
  k  <- ks_at(0.1173)
  g0 <- k$nuc_grad_method()
  g1 <- k$nuc_grad_method(); g1$grid_response <- TRUE
  fd <- (ks_at(0.1173 + h)$e_tot - ks_at(0.1173 - h)$e_tot) / (2 * h / bohr)
  data.frame(functional = toupper(xc), level = level,
             analytic = g0$kernel()[1, 3], with_grid_response = g1$kernel()[1, 3],
             finite_difference = fd)
}
gr_tab <- do.call(rbind, list(dE_dz_O("pbe", 3L), dE_dz_O("pbe", 9L),
                              dE_dz_O("scan", 3L), dE_dz_O("scan", 9L),
                              dE_dz_O("r2scan", 3L)))

# SCAN optimised with and without the grid response
scan_runs <- list(
  "SCAN, no grid response" = optimise("SCAN", "scan", level = 4L, maxsteps = 30),
  "SCAN, grid response"    = optimise("SCAN", "scan", level = 4L, maxsteps = 30,
                                      grid_response = TRUE))
```

``` r

knitr::kable(gr_tab, digits = 6, row.names = FALSE)
```

| functional | level |  analytic | with_grid_response | finite_difference |
|:-----------|------:|----------:|-------------------:|------------------:|
| PBE        |     3 | -0.014729 |          -0.014737 |         -0.014737 |
| PBE        |     9 | -0.014732 |          -0.014732 |         -0.014733 |
| SCAN       |     3 |  0.055298 |          -0.003925 |         -0.003925 |
| SCAN       |     9 | -0.011788 |          -0.003859 |         -0.003859 |
| R2SCAN     |     3 | -0.004214 |          -0.004569 |         -0.004569 |

Table 6.2: Derivative of the energy of water with respect to the z
coordinate of the O atom (Eh/Bohr): analytic gradient without and with
the grid response, and a central finite difference of the energy (step
0.001 Å).

For PBE all three agree to about 1e-5 Eh/Bohr. For SCAN the gradient
without grid response is badly wrong: +0.0553 Eh/Bohr on the level-3
grid, even with the wrong sign, and still -0.0118 on level 9, against
the true slope -0.0039. With grid response it agrees with the finite
difference on both grids. r²SCAN, whose integrand was smoothed for this
reason, is nearly right without it. An optimiser that follows an
inconsistent gradient cannot find the minimum.
[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
has the option `grid_response = TRUE` for this case:

``` r

plot_geomopt_history(scan_runs)
```

Figure 6.3: SCAN optimisation of water (grid level 4, see
[Table 4.1](#tbl-grid-levels)) without and with the grid response in the
gradient: energy above the lowest energy reached and gradient norm per
step.

Without grid response the optimisation is still not converged after 31
steps (converged: FALSE), wandering at 111.5°. With it, SCAN converges
in 4 steps to 0.9605 Å and 103.89°, close to r²SCAN and to experiment.

### 6.3 Harmonic vibrational frequencies

At each optimised structure, the second derivatives of the energy give
the harmonic force constants, and
[`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
turns them into vibrational frequencies and normal modes. Water has
three: the bend and the symmetric stretch (both $`a_1`$) and the
antisymmetric stretch ($`b_2`$). The experimental *harmonic*
frequencies, $`\omega`$ = 1648.5, 3832.2 and 3942.5 cm⁻¹, are the right
reference. The observed fundamentals (1594.7, 3657.1, 3755.9 cm⁻¹) are
lower because the real potential is anharmonic. PySCF’s analytic Hessian
covers HF and LDA, GGA and hybrid functionals (cached, about 30 s):

``` r

freq_methods <- c("HF", "SVWN", "PBE", "B3LYP", "PBE0")
water_mf_at <- function(m) {
  xyz <- opts[[m]]$xyz
  mol_m <- pyscf_M(atom = paste(sprintf("%s %.10f %.10f %.10f", xyz$symbol, xyz$x, xyz$y, xyz$z),
                                collapse = "; "), basis = basis, verbose = 0L)
  mf <- if (m == "HF") scf_RHF(mol_m) else {
    k <- dft_RKS(mol_m); k$xc <- opt_methods[[m]]; k$grids$level <- 4L; k }
  mf$kernel()
  mf
}
freqs <- do.call(rbind, lapply(freq_methods, function(m) {
  f <- harmonic_analysis(water_mf_at(m))$freq_wavenumber
  data.frame(method = m, mode = c("bend", "symmetric stretch", "antisymmetric stretch"),
             omega_cm = f)
}))
```

``` r

omega_exp <- c(bend = 1648.5, "symmetric stretch" = 3832.2, "antisymmetric stretch" = 3942.5)
freq_wide <- reshape(freqs, idvar = "method", timevar = "mode", direction = "wide")
names(freq_wide) <- sub("omega_cm.", "", names(freq_wide), fixed = TRUE)
freq_wide <- rbind(freq_wide, data.frame(method = "experiment (harmonic)", t(omega_exp),
                                         check.names = FALSE))
freq_wide$mean_abs_dev_pc <- 100 * rowMeans(abs(sweep(as.matrix(freq_wide[, names(omega_exp)]),
                                                      2, omega_exp, "/") - 1))
knitr::kable(freq_wide, digits = c(0, 1, 1, 1, 1), row.names = FALSE)
```

| method | bend | symmetric stretch | antisymmetric stretch | mean_abs_dev_pc |
|:---|---:|---:|---:|---:|
| HF | 1752.9 | 4126.7 | 4226.5 | 7.1 |
| SVWN | 1560.6 | 3717.1 | 3825.3 | 3.8 |
| PBE | 1606.5 | 3700.0 | 3802.5 | 3.2 |
| B3LYP | 1639.5 | 3800.0 | 3900.3 | 0.8 |
| PBE0 | 1644.3 | 3862.4 | 3965.5 | 0.5 |
| experiment (harmonic) | 1648.5 | 3832.2 | 3942.5 | 0.0 |

Table 6.3: Harmonic vibrational frequencies of water (cm⁻¹) at each
method’s optimised structure, the experimental harmonic frequencies, and
the mean absolute relative deviation.

``` r

freqs$deviation_pc <- 100 * (freqs$omega_cm / omega_exp[freqs$mode] - 1)
plot_method_comparison(freqs, x = "method", y = "deviation_pc", colour = "mode", type = "bar",
                       colors = c(bend = "#66c2a5", "symmetric stretch" = "#fc8d62",
                                  "antisymmetric stretch" = "#8da0cb"),
                       hover = "omega_cm", digits = 5,
                       reference = data.frame(value = 0, label = "experiment"),
                       ylab = "ω − ω(experiment) (%)")
```

Figure 6.4: Harmonic frequencies of water relative to the experimental
harmonic frequencies (%) for each method and mode.

- **HF** frequencies are too high, by 7.1 % on average (stretches 4127
  and 4227 cm⁻¹). The bonds are too short and too stiff. Compared with
  the observed fundamentals, HF frequencies are therefore traditionally
  scaled by about 0.9, a factor that absorbs both the method error and
  the anharmonicity.
- **LDA and GGA** frequencies are too low (PBE 3.2 %), matching their
  too long and too soft bonds.
- **Hybrids** are closest: B3LYP 0.8 % and PBE0 0.5 % from the harmonic
  reference. Against the observed fundamentals they are still about 143
  cm⁻¹ too high for the B3LYP symmetric stretch, the anharmonicity;
  scaling factors for hybrid functionals are therefore about 0.96–0.97.

The three normal modes of water at the B3LYP structure; the buttons
switch between them:

``` r

mf_b3 <- water_mf_at("B3LYP")
modes_b3 <- harmonic_analysis(mf_b3)
mode_names <- sprintf("%s (%.0f cm⁻¹)", c("bend", "symmetric stretch", "antisymmetric stretch"),
                      modes_b3$freq_wavenumber)
vm <- NGLVieweR_mole(mf_b3, representation = NULL)
for (k in 1:3) vm <- addNormalMode(vm, mf_b3, modes_b3, mode = k, amplitude = 0.3)
for (k in 1:3) vm <- addVisibilityToggle(vm, mode_names[k], names = sprintf("mode %d", k),
                                         visible = k == 1)
vm
```

Figure 6.5: Normal modes of water at the B3LYP/cc-pVTZ structure
(animated): bend, symmetric stretch and antisymmetric stretch with their
harmonic frequencies.

**Summary of the example.** Optimised structures and harmonic
frequencies follow the same pattern as the densities of example 5: HF
bonds too short and stiff, LDA/GGA bonds too long and soft, hybrids in
between and close to experiment. Optimising with a meta-GGA such as SCAN
needs a gradient consistent with the energy, which in PySCF means the
grid response.

## 7 Dipole moments, quadrupoles and atomic charges

### 7.1 Moments of the density

The density describes how the charge of a molecule is distributed, and
its moments are measurable: the **dipole moment**
``` math
\boldsymbol\mu = \sum_A Z_A \mathbf R_A - \int \rho(\mathbf r)\, \mathbf r\, d\mathbf r
```
(from the Stark effect in microwave spectra) and, for a molecule without
a dipole such as CO₂, the **quadrupole moment**
$`\Theta_{zz} = \tfrac12 \sum q\,(3z^2 - r^2)`$ (from the birefringence
a field gradient induces in the gas). They are simple tests of a density
from far away, where molecules feel each other’s electrostatics. Three
molecules at their experimental equilibrium structures: the HF molecule
(H–F 0.9168 Å), water as before, and CO₂ (C=O 1.1600 Å).

The moment is also a derivative of the energy: in a weak electric field
$`F`$ along $`z`$, $`E(F) = E(0) - \mu_z F - \dots`$, so
$`\mu_z = -\partial E/\partial F`$. For HF and Kohn-Sham the expectation
value of the density equals this derivative, because the energy is
stationary with respect to the orbitals (the Hellmann-Feynman theorem).
For CCSD it does not: the CCSD energy is not stationary with respect to
the HF orbitals, and the *unrelaxed* density of `make_rdm1()` (example
5) misses the orbital response. A **finite field**, a central difference
of the energies at $`\pm F`$, gives the relaxed value of any method,
also of CCSD(T), which has no density in PySCF; it is the reference
here.

``` r

geometries <- c(HF  = "F 0 0 0; H 0 0 0.9168",       # r_e 0.9168 Å
                H2O = water,
                CO2 = "C 0 0 0; O 0 0 1.1600; O 0 0 -1.1600")   # r_e 1.1600 Å
D_per_au <- 2.541746                                  # Debye per atomic unit of dipole
dipole_bases <- c("cc-pVDZ", "cc-pVTZ", "aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ")
cc <- pyscf_import("cc")

# Energy of a molecule with an extra one-electron operator V added to the
# core Hamiltonian: HF, a functional (xc), or CCSD / CCSD(T) on top of HF
perturbed_energy <- function(mol, V, xc = "HF", post = c("none", "ccsd", "ccsd(t)")) {
  post <- match.arg(post)
  mf <- if (xc == "HF") scf_RHF(mol) else { k <- dft_RKS(mol); k$xc <- xc; k$grids$level <- 5L; k }
  h <- mf$get_hcore() + V
  reticulate::py_set_attr(mf, "get_hcore", function(...) h)
  mf$conv_tol <- 1e-11
  mf$kernel()
  if (post == "none") return(mf$e_tot)
  ccsd <- cc$CCSD(mf)
  ccsd$conv_tol <- 1e-9
  ccsd$kernel()
  if (post == "ccsd") ccsd$e_tot else ccsd$e_tot + ccsd$ccsd_t()
}

# Dipole moment along z by finite field: an electric field F along z adds
# F z for each electron and -F Z_A z_A for each nucleus, and mu_z = -dE/dF
field_dipole <- function(mol, xc = "HF", post = "none", F = 1e-3) {
  z  <- mol$intor("int1e_r")[3, , ]
  Zz <- sum(mol$atom_charges() * mol$atom_coords()[, 3])
  E  <- sapply(c(F, -F), function(f) perturbed_energy(mol, f * z, xc, post) - f * Zz)
  -(E[1] - E[2]) / (2 * F) * D_per_au
}
```

`perturbed_energy()` replaces the core Hamiltonian of the SCF object
(`get_hcore`) by one with the field term; CCSD and (T) then use the
orbitals and Fock matrix of the molecule in the field.

``` r

mol_w <- pyscf_M(atom = water, basis = "aug-cc-pvtz", verbose = 0L)
analytic <- function(mf) mf$dip_moment(unit = "Debye", verbose = 0L)[3]
ff_rows <- lapply(c(HF = "HF", PBE = "pbe", B3LYP = "b3lyp"), function(xc) {
  mf <- if (xc == "HF") scf_RHF(mol_w) else { k <- dft_RKS(mol_w); k$xc <- xc; k$grids$level <- 5L; k }
  mf$conv_tol <- 1e-11
  mf$kernel()
  c(analytic = analytic(mf), field = field_dipole(mol_w, xc))
})
hf_ref <- scf_RHF(mol_w)
invisible(hf_ref$kernel())
ccsd_ref <- cc$CCSD(hf_ref)
invisible(ccsd_ref$kernel())
D_ccsd_w <- hf_ref$mo_coeff %*% ccsd_ref$make_rdm1() %*% t(hf_ref$mo_coeff)
ff_rows$CCSD <- c(analytic = hf_ref$dip_moment(dm = D_ccsd_w, unit = "Debye", verbose = 0L)[3],
                  field = field_dipole(mol_w, post = "ccsd"))
ff_rows$`CCSD(T)` <- c(analytic = NA, field = field_dipole(mol_w, post = "ccsd(t)"))
dipole_ff <- data.frame(method = names(ff_rows),
                        expectation_D = -sapply(ff_rows, `[[`, "analytic"),
                        finite_field_D = -sapply(ff_rows, `[[`, "field"))
dipole_ff$difference_mD <- 1000 * (dipole_ff$finite_field_D - dipole_ff$expectation_D)
knitr::kable(dipole_ff, row.names = FALSE, digits = c(0, 5, 5, 2),
             col.names = c("method", "expectation value (D)", "finite field (D)",
                           "difference (mD)"))
```

| method  | expectation value (D) | finite field (D) | difference (mD) |
|:--------|----------------------:|-----------------:|----------------:|
| HF      |               1.98355 |          1.98354 |            0.00 |
| PBE     |               1.79627 |          1.79626 |           -0.01 |
| B3LYP   |               1.85433 |          1.85433 |           -0.01 |
| CCSD    |               1.85305 |          1.86542 |           12.37 |
| CCSD(T) |                    NA |          1.84294 |              NA |

Table 7.1: Dipole moment of water (aug-cc-pVTZ, D): expectation value of
the density against a finite field (F = ±0.001 au); for CCSD the
expectation value is that of the unrelaxed density.

For HF, PBE and B3LYP the two numbers agree to 0.01 mD, the precision of
the finite difference. The unrelaxed CCSD density gives a dipole 12 mD
smaller than the relaxed one: small, but larger than many of the
differences between functionals below. The triples lower the CCSD dipole
by 22 mD.

### 7.2 Functional and basis set

Every method of the earlier examples, with five basis sets: cc-pVDZ and
cc-pVTZ, and the same with diffuse functions (aug-cc-pVDZ, aug-cc-pVTZ,
aug-cc-pVQZ). Each run also stores the quadrupole moment
(`quad_moment()`, traceless, Debye Å) and the charge of the first atom
in four schemes, used in the next sections.

``` r

dipole_xc <- c(HF = "HF", SVWN = "svwn", PBE = "pbe", TPSS = "tpss", SCAN = "scan",
               B3LYP = "b3lyp", PBE0 = "pbe0")
moment_runs <- do.call(rbind, lapply(names(geometries), function(m) {
  do.call(rbind, lapply(dipole_bases, function(b) {
    mol_mb <- pyscf_M(atom = geometries[[m]], basis = tolower(b), verbose = 0L)
    do.call(rbind, lapply(names(dipole_xc), function(meth) {
      xc <- dipole_xc[[meth]]
      mf <- if (xc == "HF") scf_RHF(mol_mb) else { k <- dft_RKS(mol_mb); k$xc <- xc; k$grids$level <- 5L; k }
      t0 <- proc.time()[["elapsed"]]
      mf$kernel()
      data.frame(molecule = m, basis = b, method = meth,
                 dipole_D = sqrt(sum(mf$dip_moment(unit = "Debye", verbose = 0L)^2)),
                 Theta_zz_DA = mf$quad_moment(unit = "DebyeAngstrom", verbose = 0L)[3, 3],
                 mulliken = atomic_charges(mf, "mulliken")[[1]],
                 meta_lowdin = atomic_charges(mf, "meta_lowdin")[[1]],
                 iao = atomic_charges(mf, "iao")[[1]],
                 esp = esp_charges(mf)[[1]],
                 seconds = proc.time()[["elapsed"]] - t0, converged = mf$converged)
    }))
  }))
}))
c(runs = nrow(moment_runs), all_converged = all(moment_runs$converged),
  total_seconds = round(sum(moment_runs$seconds)))
```

             runs all_converged total_seconds
              105             1           150 

The CCSD(T) dipoles by finite field, for the HF molecule and water in
the same basis sets (about a minute together):

``` r

ccsdt_dipoles <- do.call(rbind, lapply(c("HF", "H2O"), function(m) {
  do.call(rbind, lapply(dipole_bases, function(b) {
    mol_mb <- pyscf_M(atom = geometries[[m]], basis = tolower(b), verbose = 0L)
    data.frame(molecule = m, basis = b, method = "CCSD(T)",
               dipole_D = abs(field_dipole(mol_mb, post = "ccsd(t)")))
  }))
}))
```

``` r

dipole_exp_HF <- 1.803     # HF, equilibrium dipole moment from the dipole function (D)
dip_long <- rbind(moment_runs[moment_runs$molecule != "CO2", c("molecule", "basis", "method", "dipole_D")],
                  ccsdt_dipoles)
dip_long$molecule <- c(HF = "HF molecule", H2O = "water")[dip_long$molecule]
dip_ref <- data.frame(molecule = c("HF molecule", "water"), value = c(dipole_exp_HF, dipole_exp),
                      label = c("experiment (μe)", "experiment (μ0)"))
plot_method_comparison(dip_long, x = "basis", y = "dipole_D", colour = "method",
                       panel = "molecule", reference = dip_ref, colors = method_cols,
                       ylab = "dipole moment (D)", digits = 4)
```

Figure 7.1: Dipole moments of the HF molecule and water against the
basis set, at the experimental structures; dashed lines: experiment (HF:
equilibrium value μe; water: ground vibrational state μ0).

``` r

at_tz <- moment_runs[moment_runs$basis == "aug-cc-pVTZ", ]
ref_tz <- ccsdt_dipoles[ccsdt_dipoles$basis == "aug-cc-pVTZ", ]
pick <- function(m, col) at_tz[[col]][at_tz$molecule == m]
dip_tab <- data.frame(method = at_tz$method[at_tz$molecule == "HF"],
                      HF = pick("HF", "dipole_D"), H2O = pick("H2O", "dipole_D"),
                      CO2 = pick("CO2", "Theta_zz_DA"))
dip_tab$dHF  <- 1000 * (dip_tab$HF  - ref_tz$dipole_D[ref_tz$molecule == "HF"])
dip_tab$dH2O <- 1000 * (dip_tab$H2O - ref_tz$dipole_D[ref_tz$molecule == "H2O"])
knitr::kable(dip_tab[c("method", "HF", "dHF", "H2O", "dH2O", "CO2")], digits = c(0, 3, 0, 3, 0, 3),
             col.names = c("method", "μ(HF) (D)", "Δ (mD)", "μ(H₂O) (D)", "Δ (mD)",
                           "Θzz(CO₂) (D Å)"))
```

| method | μ(HF) (D) | Δ (mD) | μ(H₂O) (D) | Δ (mD) | Θzz(CO₂) (D Å) |
|:-------|----------:|-------:|-----------:|-------:|---------------:|
| HF     |     1.925 |    132 |      1.984 |    141 |         -5.139 |
| SVWN   |     1.797 |      4 |      1.857 |     14 |         -4.198 |
| PBE    |     1.746 |    -47 |      1.796 |    -47 |         -4.176 |
| TPSS   |     1.757 |    -36 |      1.805 |    -38 |         -4.212 |
| SCAN   |     1.789 |     -4 |      1.839 |     -4 |         -4.336 |
| B3LYP  |     1.801 |      8 |      1.854 |     11 |         -4.507 |
| PBE0   |     1.803 |     10 |      1.859 |     16 |         -4.370 |

Table 7.2: Dipole moments (aug-cc-pVTZ, D) and their deviation from
CCSD(T) (mD), and the quadrupole moment of CO₂ (aug-cc-pVTZ, D Å;
CCSD(T) by finite field gradient, see below).

- **Diffuse functions matter more than the functional for water.** From
  cc-pVTZ to aug-cc-pVTZ the dipole of water drops by 0.04–0.08 D for
  every method (B3LYP 1.918 → 1.854 D). The dipole measures the density
  far from the nuclei, the tail described by the diffuse functions;
  cc-pVTZ, the basis of the earlier examples, cannot describe it, which
  is why in example 2 the GGAs seemed best and the hybrids too high.
  With diffuse functions aug-cc-pVTZ is converged to better than 0.01 D
  (aug-cc-pVQZ changes it by at most 0.006 D).
- **HF is too polar**, by 132 mD for the HF molecule and 141 mD for
  water: without correlation the electrons stay too much on the
  electronegative atom.
- **PBE and TPSS are not polar enough, SCAN and the hybrids are close.**
  PBE is 47 and 47 mD too low, TPSS 36 and 38 mD; their delocalisation
  error (example 3) spreads the electrons too evenly between the atoms.
  SCAN, the meta-GGA built on more exact conditions, is within 4 mD of
  CCSD(T). Exact exchange counteracts the delocalisation too: B3LYP is
  within 11 mD of CCSD(T), PBE0 within 16 mD. LDA (SVWN) is surprisingly
  good here, a cancellation of errors rather than a better density
  (example 5).
- **Against experiment.** CCSD(T)/aug-cc-pVQZ gives 1.800 D for the HF
  molecule, against the measured equilibrium value 1.803 D, and 1.853 D
  for water against 1.855 D. The measured values of the ground
  vibrational state are larger, because the dipole grows as the bond
  stretches: for the HF molecule 1.827 D instead of 1.803 D, a
  difference as large as the errors of the best functionals.

### 7.3 The quadrupole moment of CO₂

CO₂ has no dipole, but a large quadrupole: the oxygen ends are negative
and the carbon positive, $`\Theta_{zz} < 0`$. The measured values are
−4.28 ± 0.18 D Å (Graham et al. 1998) and −4.02 ± 0.12 D Å (1989), from
−14.27 and −13.4 × 10⁻⁴⁰ C m². The CCSD(T) reference comes from a finite
field *gradient*: the operator $`(3z^2 - r^2)/2`$ added to the core
Hamiltonian, with the HF value checked against `quad_moment()`.

``` r

# The quadrupole Theta_zz = 1/2 sum q (3 z^2 - r^2) by a finite field
# gradient: the operator -(3 z^2 - r^2)/2 for the electrons, and the
# nuclear part added afterwards
field_quadrupole <- function(mol, xc = "HF", post = "none", lambda = 5e-4) {
  rr <- mol$intor("int1e_rr")                     # 9 x n x n: xx, xy, ..., zz
  op <- -0.5 * (3 * rr[9, , ] - (rr[1, , ] + rr[5, , ] + rr[9, , ]))
  R <- mol$atom_coords()
  nuc <- 0.5 * sum(mol$atom_charges() * (3 * R[, 3]^2 - rowSums(R^2)))
  E <- sapply(c(lambda, -lambda), function(l) perturbed_energy(mol, l * op, xc, post))
  ((E[1] - E[2]) / (2 * lambda) + nuc) * D_per_au * 0.52917721      # Debye Ångström
}
co2_ccsdt <- do.call(rbind, lapply(c("aug-cc-pVDZ", "aug-cc-pVTZ"), function(b) {
  mol_c <- pyscf_M(atom = geometries[["CO2"]], basis = tolower(b), verbose = 0L)
  data.frame(molecule = "CO2", basis = b, method = "CCSD(T)",
             Theta_zz_DA = field_quadrupole(mol_c, post = "ccsd(t)"),
             Theta_HF_check = field_quadrupole(mol_c))
}))
co2_ccsdt
```

      molecule       basis  method Theta_zz_DA Theta_HF_check
    1      CO2 aug-cc-pVDZ CCSD(T)   -4.459392      -5.239400
    2      CO2 aug-cc-pVTZ CCSD(T)   -4.300818      -5.139249

``` r

quad_long <- rbind(moment_runs[moment_runs$molecule == "CO2", c("basis", "method", "Theta_zz_DA")],
                   co2_ccsdt[c("basis", "method", "Theta_zz_DA")])
quad_ref <- data.frame(value = c(-4.28, -4.02), label = c("experiment (1998)", "experiment (1989)"))
plot_method_comparison(quad_long, x = "basis", y = "Theta_zz_DA", colour = "method",
                       reference = quad_ref, colors = method_cols,
                       ylab = "Θzz (D Å)", digits = 4)
```

Figure 7.2: Quadrupole moment Θzz of CO₂ against the basis set; CCSD(T)
by finite field gradient (aug-cc-pVDZ, aug-cc-pVTZ); dashed lines: the
two measured values.

The HF value check: finite field gradient -5.1392 D Å, `quad_moment()`
-5.1391 D Å. CCSD(T)/aug-cc-pVTZ gives -4.30 D Å, on the newer
measurement. The pattern is that of the dipoles: HF too large (-5.14),
PBE too small (-4.18), B3LYP (-4.51) too large here, SCAN and PBE0
(-4.34, -4.37) closest. A quadrupole weights the density with $`r^2`$
and is even more sensitive to the basis than a dipole: from cc-pVDZ to
aug-cc-pVQZ the B3LYP value moves by 0.32 D Å.

### 7.4 Atomic charges are not observables

A dipole is measured; an **atomic charge** is defined. The density has
no boundaries between atoms, and each charge scheme draws them
differently:

- **Mulliken** (`atomic_charges(mf)`): each basis function’s share of
  the density goes to its atom, overlap shared equally. Simple, but a
  diffuse function on oxygen also describes density near the hydrogens.
- **meta-Löwdin** (`atomic_charges(mf, "meta_lowdin")`, PySCF’s default
  population analysis): the same on orthogonalised atomic orbitals.
- **IAO** (`atomic_charges(mf, "iao")`): intrinsic atomic orbitals
  (Knizia 2013), the occupied orbitals expressed exactly in a minimal
  set of polarised atomic orbitals; nearly independent of the basis.
- **ESP** (`esp_charges(mf)`): point charges on the atoms fitted to the
  electrostatic potential outside the molecule (Merz-Kollman: points on
  shells at 1.4–2.0 times the van der Waals radii), the charges used in
  force fields.

``` r

scheme_cols <- c(Mulliken = "#999999", "meta-Löwdin" = "#66a61e", IAO = "#7570b3", ESP = "#d95f02")
b3 <- moment_runs[moment_runs$method == "B3LYP", ]
charges_long <- do.call(rbind, Map(function(col, scheme) {
  data.frame(atom = c(HF = "F in HF", H2O = "O in water", CO2 = "C in CO₂")[b3$molecule],
             basis = b3$basis, scheme = scheme, charge = b3[[col]])
}, c("mulliken", "meta_lowdin", "iao", "esp"), names(scheme_cols)))
plot_method_comparison(charges_long, x = "basis", y = "charge", colour = "scheme",
                       panel = "atom", colors = scheme_cols, ylab = "atomic charge (e)",
                       digits = 3, ncol = 3)
```

Figure 7.3: Charge of the F atom in the HF molecule, the O atom in water
and the C atom in CO₂ (B3LYP) in four charge schemes against the basis
set.

The Mulliken charge of carbon in CO₂ runs from 0.28 to 0.88, and the
oxygen of water from -0.15 to -0.58, without any trend: a larger basis
is not a better Mulliken charge. IAO and ESP charges change by at most
0.06 e over all five basis sets, meta-Löwdin charges mainly between
cc-pVDZ and the larger sets. The stable schemes still disagree with each
other by about 0.05 e: the number depends on the definition.

``` r

mw_tz <- lapply(dipole_xc, function(xc) {
  mol_t <- pyscf_M(atom = water, basis = "aug-cc-pvtz", verbose = 0L)
  mf <- if (xc == "HF") scf_RHF(mol_t) else { k <- dft_RKS(mol_t); k$xc <- xc; k$grids$level <- 5L; k }
  mf$kernel()
  mf
})
dipole_of_charges <- function(mf, q) {
  xyz <- as.matrix(as.data.frame(as_molecule(mf))[c("x", "y", "z")])
  sqrt(sum(colSums(xyz * q)^2)) * 4.803204      # e Å to Debye
}
charge_tab <- data.frame(
  method = names(dipole_xc),
  F_iao = pick("HF", "iao"), F_esp = pick("HF", "esp"),
  O_iao = pick("H2O", "iao"), O_esp = pick("H2O", "esp"),
  C_iao = pick("CO2", "iao"), C_esp = pick("CO2", "esp"),
  mu_density = sapply(mw_tz, function(mf) sqrt(sum(mf$dip_moment(unit = "Debye", verbose = 0L)^2))),
  mu_esp = sapply(mw_tz, function(mf) dipole_of_charges(mf, esp_charges(mf))))
knitr::kable(charge_tab, digits = c(0, rep(3, 8)), row.names = FALSE,
             col.names = c("method", "F, IAO", "F, ESP", "O, IAO", "O, ESP", "C, IAO", "C, ESP",
                           "μ(H₂O), density", "μ(H₂O), ESP charges"))
```

| method | F, IAO | F, ESP | O, IAO | O, ESP | C, IAO | C, ESP | μ(H₂O), density | μ(H₂O), ESP charges |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| HF | -0.485 | -0.441 | -0.744 | -0.727 | 0.883 | 0.834 | 1.984 | 2.047 |
| SVWN | -0.476 | -0.412 | -0.748 | -0.684 | 0.637 | 0.674 | 1.857 | 1.926 |
| PBE | -0.471 | -0.401 | -0.736 | -0.662 | 0.652 | 0.672 | 1.796 | 1.866 |
| TPSS | -0.472 | -0.403 | -0.734 | -0.665 | 0.669 | 0.678 | 1.805 | 1.874 |
| SCAN | -0.476 | -0.410 | -0.744 | -0.678 | 0.708 | 0.698 | 1.839 | 1.909 |
| B3LYP | -0.475 | -0.413 | -0.738 | -0.682 | 0.710 | 0.726 | 1.854 | 1.921 |
| PBE0 | -0.477 | -0.413 | -0.743 | -0.684 | 0.712 | 0.705 | 1.859 | 1.927 |

Table 7.3: Charges of the first atom (F, O, C) from IAO and ESP charges
for each method (aug-cc-pVTZ, e), and the dipole moment of water from
its ESP charges against that of the density (D).

- **Charges follow the dipoles.** HF gives the most ionic ESP charges,
  PBE the least; the hybrids lie between. The IAO charges hardly depend
  on the method, except for the carbon of CO₂. For CO₂ the carbon is
  0.83 e (ESP) with HF and 0.67 e with PBE, the same ordering as the
  quadrupole moments.
- **ESP charges approximate the moments they were fitted to.** The ESP
  charges of water give a dipole up to 0.07 D larger than the density’s:
  point charges on the atoms cannot describe the lone pairs of oxygen.
  `esp_charges(mf, dipole = TRUE)` adds the dipole as a constraint. For
  CO₂ the B3LYP charges give $`\Theta_{zz} = 2 q_\text{O} R^2`$ = -4.69
  D Å against -4.51 D Å from the density.

### 7.5 The electrostatic potential in 3D

The potential that the charges try to reproduce, on the surface $`\rho`$
= 0.002 e/Bohr³ (about the van der Waals surface): red where it is
negative (electron rich), blue where it is positive. Atom labels are the
ESP charges, the arrow the dipole moment (B3LYP/aug-cc-pVTZ); both
molecules are in one viewer ([Figure 7.4](#fig-mep)). For CO₂ no arrow:
the negative ends and the positive belt around carbon are the
quadrupole.

``` r

# a 45^3 grid (instead of the default 60^3) keeps the page smaller; the
# surface is still smooth
mf_w <- mw_tz$B3LYP
mol_c <- pyscf_M(atom = geometries[["CO2"]], basis = "aug-cc-pvtz", verbose = 0L)
mf_c <- dft_RKS(mol_c)
mf_c$xc <- "b3lyp"
invisible(mf_c$kernel())
mep_views <- list(
  water = NGLVieweR_mole(mf_w) |>
    addMep(mf_w, nx = 45, ny = 45, nz = 45) |>
    addAtomValues(esp_charges(mf_w)) |>
    addDipole(mf_w),
  "CO₂" = NGLVieweR_mole(mf_c) |>
    addMep(mf_c, nx = 45, ny = 45, nz = 45) |>
    addAtomValues(esp_charges(mf_c)))
NGLVieweR_gallery(mep_views, ncol = 2,
                  captions = c("ESP charges, dipole moment", "ESP charges"))
```

Figure 7.4: Electrostatic potential on the 0.002 e/Bohr³ density surface
(B3LYP/aug-cc-pVTZ) with ESP charges: water with its dipole moment, and
CO₂. One viewer for both: click a picture to load it.

[`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md)
takes ordinary Ouroboros viewers and shows them in one viewer, with a
picture of each below it. A page can hold only a few separate 3D
viewers: each needs WebGL contexts, of which a browser allows about 16
per page.

**Summary of the example.** Dipole and quadrupole moments need diffuse
basis functions first: without them the basis error is as large as the
differences between functionals. With aug-cc-pVTZ, HF is too polar, PBE
and TPSS not polar enough, and SCAN and the hybrids B3LYP and PBE0 are
within 0.02 D of CCSD(T), which itself agrees with experiment once
vibrational averaging is remembered. Atomic charges are definitions
rather than observables: Mulliken charges change erratically with the
basis, IAO and ESP charges are stable, and ESP charges reproduce the
electrostatics they were fitted to.

## 8 Spin-polarised O₂: the triplet ground state

### 8.1 Two unpaired electrons

O₂ has 16 electrons, and the last two go into the two degenerate
antibonding π\* orbitals (π\*_(x), π\*_(y)). Hund’s rule puts one
electron in each, with parallel spins: the ground state X ³Σ_(g)⁻ is a
**triplet**, which is why liquid oxygen is paramagnetic. A closed-shell
description, both electrons in π\*_(x), is a singlet and an excited
state. The two lowest singlets lie 0.98 eV (a ¹Δ_(g)) and 1.64 eV (b
¹Σ_(g)⁺) above the triplet.

Spin enters DFT as two densities, $`\rho_\alpha`$ and $`\rho_\beta`$:
the exchange-correlation functional depends on both (spin-density
functional theory), and the unrestricted Kohn-Sham equations
([`dft_UKS()`](https://rdrr.io/pkg/RPySCF/man/dft_UKS.html)) have
separate α and β orbitals, as UHF has. Their difference, the **spin
density** $`\rho_\alpha - \rho_\beta`$, integrates to $`2S`$ = 2 for the
triplet.

The calculations use the D_(2h) point group, a subgroup of the full
D_(∞h) symmetry of O₂: D_(2h) keeps π\*_(x) (B_(2g)) and π\*_(y)
(B_(3g)) apart, so that each can be occupied on its own through
`irrep_nelec`. `o2_scf()` runs an SCF with a level shift first (a
steadier start for open shells) and converges without it.

``` r

r_O2 <- 1.2075                         # experimental bond length (Å)
o2_atom <- function(r) sprintf("O 0 0 %.6f; O 0 0 %.6f", r / 2, -r / 2)
# D2h, a subgroup of the full D∞h symmetry: it keeps the two π* orbitals
# (B2g, B3g) apart, so that each can be occupied on its own
o2_mol <- function(spin, r = r_O2) pyscf_M(atom = o2_atom(r), basis = basis, spin = spin,
                                           symmetry = "D2h", verbose = 0L)
o2_methods <- c(HF = "HF", PBE = "pbe", B3LYP = "b3lyp")
o2_scf <- function(xc, mol, type = c("U", "R", "RO"), occupation = NULL) {
  type <- match.arg(type)
  mf <- switch(type,
    U  = if (xc == "HF") scf_UHF(mol)  else { k <- dft_UKS(mol);  k$xc <- xc; k },
    R  = if (xc == "HF") scf_RHF(mol)  else { k <- dft_RKS(mol);  k$xc <- xc; k },
    RO = if (xc == "HF") scf_ROHF(mol) else { k <- dft_ROKS(mol); k$xc <- xc; k })
  if (!is.null(occupation)) mf$irrep_nelec <- occupation
  mf$level_shift <- 0.3                 # steadier start; removed for the final cycles
  mf$max_cycle <- 200L
  mf$conv_tol <- 1e-9
  mf$kernel()
  mf$level_shift <- 0
  mf$kernel(mf$make_rdm1())
  mf
}
```

### 8.2 The triplet, the closed-shell singlet and a broken-symmetry singlet

Four determinants for each method, at the experimental bond length
(1.2075 Å):

- **triplet, unrestricted** (UHF, UKS): α and β orbitals free;
- **triplet, restricted open-shell** (ROHF, ROKS): one set of spatial
  orbitals, the doubly occupied ones identical for both spins;
- **closed-shell singlet** (RHF, RKS): both π\* electrons in π\*_(x)
  (`irrep_nelec = list(B2g = 2, B3g = 0)`);
- **broken-symmetry singlet** (UHF, UKS with $`M_S = 0`$): α in π\*_(x),
  β in π\*_(y) (`list(B2g = c(1, 0), B3g = c(0, 1))`).

Neither singlet determinant is a pure state. π\*_(x)² is an equal
mixture of a ¹Δ_(g) and the ¹Σ_(g)⁺ state, so its energy approximates
their mean, 1.31 eV above the triplet. The broken-symmetry determinant
is an equal mixture of ¹Δ_(g) and the $`M_S = 0`$ component of the
triplet; Ziegler, Rauk and Baerends’ **sum method** then gives
$`E(^1\Delta_g) = 2E_\text{BS} - E_\text{T}`$, so that
$`T_e(^1\Delta_g) = 2(E_\text{BS} - E_\text{T})`$.

``` r

# not cached: the chunk keeps PySCF objects, which a knitr cache cannot hold
Eh_eV_o2 <- 27.211386
T_e_Delta <- 0.9817      # a ¹Δg term value (7918 cm⁻¹), eV
T_e_Sigma <- 1.6360      # b ¹Σg⁺ term value (13195 cm⁻¹), eV
mol_T <- o2_mol(2L)
mol_S <- o2_mol(0L)
o2_states <- lapply(o2_methods, function(xc) list(
  triplet    = o2_scf(xc, mol_T, "U"),
  restricted = o2_scf(xc, mol_T, "RO"),
  closed     = o2_scf(xc, mol_S, "R", list(B2g = 2L, B3g = 0L)),
  broken     = o2_scf(xc, mol_S, "U", list(B2g = c(1L, 0L), B3g = c(0L, 1L)))))
o2_tab <- do.call(rbind, lapply(names(o2_states), function(m) {
  s <- o2_states[[m]]
  E <- sapply(s, function(mf) mf$e_tot)
  data.frame(method = m, E_triplet_Eh = E[["triplet"]],
             S2_triplet = s$triplet$spin_square()[[1]],
             U_minus_RO_mEh = 1000 * (E[["triplet"]] - E[["restricted"]]),
             closed_eV = (E[["closed"]] - E[["triplet"]]) * Eh_eV_o2,
             S2_broken = s$broken$spin_square()[[1]],
             broken_eV = (E[["broken"]] - E[["triplet"]]) * Eh_eV_o2,
             Delta_eV = 2 * (E[["broken"]] - E[["triplet"]]) * Eh_eV_o2,
             converged = all(sapply(s, function(mf) mf$converged)))
}))
knitr::kable(o2_tab[names(o2_tab) != "converged"], row.names = FALSE,
             digits = c(0, 6, 4, 1, 3, 4, 3, 3),
             col.names = c("method", "E triplet (Eh)", "⟨S²⟩ triplet", "U − RO (mEh)",
                           "closed shell − T (eV)", "⟨S²⟩ broken", "broken − T (eV)",
                           "Tₑ(¹Δg), sum method (eV)"))
```

| method | E triplet (Eh) | ⟨S²⟩ triplet | U − RO (mEh) | closed shell − T (eV) | ⟨S²⟩ broken | broken − T (eV) | Tₑ(¹Δg), sum method (eV) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| HF | -149.6752 | 2.0426 | -22.6 | 2.337 | 1.0255 | 0.761 | 1.523 |
| PBE | -150.2395 | 2.0040 | -2.4 | 1.652 | 1.0023 | 0.385 | 0.771 |
| B3LYP | -150.3809 | 2.0082 | -4.6 | 1.680 | 1.0047 | 0.436 | 0.873 |

Table 8.1: O₂ (cc-pVTZ, r = 1.2075 Å): energy and ⟨S²⟩ of the
unrestricted triplet, its energy relative to the restricted open-shell
triplet, the closed-shell and broken-symmetry singlets relative to the
triplet, and the ¹Δg term value from the sum method (experiment 0.98
eV).

- **Spin contamination.** An exact triplet has ⟨S²⟩ = $`S(S+1)`$ = 2.
  UHF gives 2.043: the α and β orbitals of the doubly occupied shells
  differ (spin polarisation), and the determinant mixes in some quintet.
  The UKS values (2.004, 2.008) are much closer to 2; for Kohn-Sham,
  ⟨S²⟩ is that of the non-interacting reference determinant and only a
  diagnostic. Letting the orbitals polarise lowers the energy by 22.6
  mEh for HF but only 2.4 mEh for PBE.
- **The closed-shell singlet is far too high** with every method (1.65
  eV with PBE against about 1.31 eV): one closed-shell determinant
  cannot be the mixture of configurations a singlet of O₂ needs. This is
  static correlation, as in stretched H₂ (example 3).
- **The sum method works for DFT.** PBE and B3LYP give 0.77 and 0.87 eV
  for the ¹Δ_(g) state (experiment 0.98 eV); HF, 1.52 eV, favours the
  triplet too strongly, because it has exchange between parallel spins
  but no correlation for the opposite spins of the singlet.

### 8.3 Orbital energies of the two spins

[`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md)
draws several unrestricted results as two panels, α and β spin, with one
column per method; the dashed lines join the same orbital of the same
spin. The two π\* electrons are α: the α π\* levels (the α HOMO,
degenerate) are occupied, the β ones (the β LUMO) empty and higher.

``` r

plot_mo_levels(list(UHF = o2_states$HF$triplet, "UKS-PBE" = o2_states$PBE$triplet,
                    "UKS-B3LYP" = o2_states$B3LYP$triplet), n = 3, unit = "Hartree")
```

Figure 8.1: Orbital energies of triplet O₂ (UHF, UKS-PBE and UKS-B3LYP;
cc-pVTZ) for α spin (left) and β spin (right); blue occupied, grey
virtual, dashed lines join the same orbital.

The gap between the occupied α π\* and the empty β π\* levels comes from
the exchange of the unpaired electrons with electrons of their own spin:
0.664 Eh for UHF, 0.086 Eh for PBE and 0.195 Eh for B3LYP, in proportion
to the exact exchange. HF virtual orbitals feel the potential of all the
other electrons and lie high (example 2); a GGA’s exchange potential is
local and splits the spins much less.

### 8.4 The spin density

The spin density of the triplet is mostly the two π\* orbitals, a ring
of α excess around the bond. Where the doubly occupied orbitals are
polarised, it also has regions of β excess. The integral of
$`|\rho_\alpha - \rho_\beta|`$ measures this: it is exactly 2 without
polarisation.

``` r

# integral of |rho_alpha - rho_beta| on the DFT grid: 2 electrons of spin
# for a triplet without spin polarisation; more where the doubly occupied
# orbitals have been polarised (negative spin density)
spin_abs <- function(mf) {
  g <- density_points(mf, spin = "spin", grid_level = 5)   # level-5 grid of the molecule
  c(spin = sum(g$weight * g$density), abs_spin = sum(g$weight * abs(g$density)))
}
o2_polar <- t(sapply(o2_states, function(s) spin_abs(s$triplet)))
knitr::kable(data.frame(method = rownames(o2_polar), o2_polar), row.names = FALSE, digits = 4,
             col.names = c("method", "∫(ρα − ρβ)", "∫|ρα − ρβ|"))
```

| method | ∫(ρα − ρβ) | ∫\|ρα − ρβ\| |
|:-------|-----------:|-------------:|
| HF     |          2 |       2.2004 |
| PBE    |          2 |       2.0369 |
| B3LYP  |          2 |       2.0584 |

Table 8.2: Integrated spin density and integrated absolute spin density
of triplet O₂ (cc-pVTZ, DFT grid level 5); without spin polarisation
both are 2.

UHF moves 0.10 electrons’ worth of spin into regions of β excess, PBE
0.018. In 3D (blue α excess, red β excess, isolevel 0.005); the buttons
switch between the methods and the broken-symmetry singlet of B3LYP, in
which the α electron fills π\*_(x) and the β electron π\*_(y):

``` r

spin_views <- list(UHF = o2_states$HF$triplet, "UKS-PBE" = o2_states$PBE$triplet,
                   "UKS-B3LYP" = o2_states$B3LYP$triplet,
                   "broken-symmetry singlet" = o2_states$B3LYP$broken)
v_o2 <- NGLVieweR_mole(o2_states$HF$triplet)
for (m in names(spin_views)) {
  v_o2 <- addDensity(v_o2, spin_views[[m]], type = "spin", isolevel = 0.005, name = m,
                     nx = 40, ny = 40, nz = 40)
}
for (m in names(spin_views)) {
  v_o2 <- addVisibilityToggle(v_o2, m, names = m, visible = m == "UHF")
}
v_o2
```

Figure 8.2: Spin density ρα − ρβ of O₂ (cc-pVTZ; blue α excess, red β
excess, isolevel 0.005): the UHF, UKS-PBE and UKS-B3LYP triplets and the
broken-symmetry B3LYP singlet; the buttons switch between them.

### 8.5 Bond length and vibration

``` r

# two scans of the triplet: the first around the experimental r_e, the
# second around its minimum; bond length and harmonic frequency from a
# quartic fit
m_O <- 15.9949146                               # mass of ¹⁶O (u)
r_e_exp <- 1.20752                             # Å
omega_exp <- 1580.19                           # harmonic frequency ω_e (cm⁻¹)
fit_bond <- function(xc, r0, step) {
  r <- r0 + step * (-3:3)
  E <- sapply(r, function(ri) o2_scf(xc, o2_mol(2L, ri), "U")$e_tot)
  k <- diatomic_constants(r, E, masses = c(m_O, m_O), fit = "polynomial", npoints = 7, degree = 4)
  c(r_e_A = k[["R_e"]], omega_cm = k[["omega_e"]])
}
bond_methods <- c(o2_methods, PBE0 = "pbe0")
o2_bond <- do.call(rbind, lapply(names(bond_methods), function(m) {
  first <- fit_bond(bond_methods[[m]], r_O2, 0.02)
  data.frame(method = m, t(fit_bond(bond_methods[[m]], first[["r_e_A"]], 0.01)))
}))
o2_bond$dr_mA <- 1000 * (o2_bond$r_e_A - r_e_exp)
o2_bond$domega_cm <- o2_bond$omega_cm - omega_exp
knitr::kable(o2_bond, row.names = FALSE, digits = c(0, 4, 0, 1, 0),
             col.names = c("method", "rₑ (Å)", "ωₑ (cm⁻¹)", "Δrₑ (mÅ)", "Δωₑ (cm⁻¹)"))
```

| method | rₑ (Å) | ωₑ (cm⁻¹) | Δrₑ (mÅ) | Δωₑ (cm⁻¹) |
|:-------|-------:|----------:|---------:|-----------:|
| HF     | 1.1587 |      1970 |    -48.8 |        390 |
| PBE    | 1.2206 |      1547 |     13.0 |        -33 |
| B3LYP  | 1.2058 |      1629 |     -1.7 |         49 |
| PBE0   | 1.1939 |      1708 |    -13.6 |        128 |

Table 8.3: Bond length and harmonic frequency of triplet O₂
(unrestricted, cc-pVTZ) from a quartic fit to seven energies around the
minimum, against experiment (r_e 1.2075 Å, ω_e 1580 cm⁻¹).

The pattern of water’s bonds (example 6) returns with larger errors: UHF
is 49 mÅ too short and 390 cm⁻¹ too stiff, PBE 13 mÅ too long, and B3LYP
(-1.7 mÅ, +49 cm⁻¹) is closest. The O=O bond has much static
correlation, which HF lacks and which the exchange-correlation
functionals describe only roughly.

**Summary of the example.** For an open-shell molecule the unrestricted
(spin-polarised) Kohn-Sham method is the default, and its spin
contamination is small compared with UHF. A singlet that needs more than
one determinant is beyond a single Kohn-Sham determinant; the
broken-symmetry sum method recovers the ¹Δ_(g) energy of O₂ to about
0.1–0.2 eV with PBE and B3LYP, while HF overestimates it by half an eV.

## 9 Atomisation energies

### 9.1 Breaking every bond

The **total atomisation energy** (TAE) is the energy needed to take a
molecule apart into its atoms,
$`\text{TAE} = \sum_A E(A) - E(\text{molecule})`$, the sum of all its
bond energies. It is the hardest common test of a method’s energy
*differences*: every bond is broken at once, and the atoms are open
shells (H ²S, C ³P, O ³P), so the molecule and its fragments differ as
much as they can in their electron pairing. The atoms are computed
unrestricted, as the lowest determinant with integer occupations (not
spherically averaged).

Thermochemistry quotes atomisation energies in kcal/mol, and the
references below are in kcal/mol too (1 kcal/mol = 1.594 mEh, the
“chemical accuracy” of the earlier examples). The references are the W4
values of Karton, Martin and co-workers, near-exact (CCSDTQ5 at the
basis-set limit, core correlation and small corrections included), as
TAE_(e) at the bottom of the well (without zero-point energy). The
calculations here are non-relativistic and without spin-orbit coupling,
so those two W4 terms are removed from the reference:

| molecule | W4 TAE_(e) | relativistic | spin-orbit | reference here |
|----------|------------|--------------|------------|----------------|
| H₂O      | 232.65     | −0.27        | −0.22      | 233.14         |
| CH₄      | 420.42     | −0.19        | −0.08      | 420.69         |
| O₂       | 120.15     | −0.18        | −0.45      | 120.78         |

Table 9.1: Reference atomisation energies (kcal/mol): W4 TAEₑ (Karton et
al. 2006; CH₄ W1 breakdown, Martin and Parthiban 2001), its scalar
relativistic and spin-orbit parts, and the non-relativistic value used
here.

Water at the page geometry, methane with C–H 1.087 Å, O₂ at 1.2075 Å
(the triplet of example 8). Every DFT run uses grid level 4; `tae_scf()`
is the open-shell SCF of example 8 without symmetry.

``` r

kcal_per_Eh <- 627.5095
r_CH <- 1.087                                        # Å
t_CH <- r_CH / sqrt(3)
tae_molecules <- list(
  H2O = list(atom = water, spin = 0L, atoms = c(O = 1, H = 2)),
  CH4 = list(atom = sprintf("C 0 0 0; H %1$.6f %1$.6f %1$.6f; H %2$.6f %2$.6f %1$.6f; H %2$.6f %1$.6f %2$.6f; H %1$.6f %2$.6f %2$.6f",
                            t_CH, -t_CH), spin = 0L, atoms = c(C = 1, H = 4)),
  O2  = list(atom = "O 0 0 0.60375; O 0 0 -0.60375", spin = 2L, atoms = c(O = 2)))
atom_spin <- c(H = 1L, C = 2L, O = 2L)               # 2S: doublet, triplet, triplet
n_core <- c(H = 0L, C = 1L, O = 1L)                  # frozen core orbitals in CCSD(T)
tae_xc <- c(HF = "HF", SVWN = "svwn", PBE = "pbe", TPSS = "tpss", SCAN = "scan",
            B3LYP = "b3lyp", PBE0 = "pbe0")

# an SCF that is unrestricted for open shells, with a level shift at first
tae_scf <- function(atom, spin, xc, basis) {
  mol <- pyscf_M(atom = atom, basis = basis, spin = spin, verbose = 0L)
  mf <- if (spin == 0L) {
    if (xc == "HF") scf_RHF(mol) else { k <- dft_RKS(mol); k$xc <- xc; k }
  } else {
    if (xc == "HF") scf_UHF(mol) else { k <- dft_UKS(mol); k$xc <- xc; k }
  }
  if (xc != "HF") mf$grids$level <- 4L
  mf$level_shift <- 0.2
  mf$max_cycle <- 200L
  mf$kernel()
  mf$level_shift <- 0
  mf$kernel(mf$make_rdm1())
  mf
}
# total atomisation energy (kcal/mol) from the molecule and its atoms
tae_value <- function(E_mol, E_atom, atoms) (sum(E_atom[names(atoms)] * atoms) - E_mol) * kcal_per_Eh
```

### 9.2 Seven methods

All methods with cc-pVDZ to cc-pVQZ (about 70 s), then with aug-cc-pVTZ
and aug-cc-pVQZ (about 200 s), cached:

``` r

tae_bases <- c("cc-pVDZ", "cc-pVTZ", "cc-pVQZ")
tae_runs_cc <- do.call(rbind, lapply(tae_bases, function(b) {
  do.call(rbind, lapply(names(tae_xc), function(m) {
    xc <- tae_xc[[m]]
    E_atom <- sapply(names(atom_spin), function(a) tae_scf(a, atom_spin[[a]], xc, tolower(b))$e_tot)
    do.call(rbind, lapply(names(tae_molecules), function(mn) {
      s <- tae_molecules[[mn]]
      mf <- tae_scf(s$atom, s$spin, xc, tolower(b))
      data.frame(molecule = mn, basis = b, method = m,
                 TAE_kcal = tae_value(mf$e_tot, E_atom, s$atoms), converged = mf$converged)
    }))
  }))
}))
```

``` r

tae_bases_aug <- c("aug-cc-pVTZ", "aug-cc-pVQZ")
tae_runs_aug <- do.call(rbind, lapply(tae_bases_aug, function(b) {
  do.call(rbind, lapply(names(tae_xc), function(m) {
    xc <- tae_xc[[m]]
    E_atom <- sapply(names(atom_spin), function(a) tae_scf(a, atom_spin[[a]], xc, tolower(b))$e_tot)
    do.call(rbind, lapply(names(tae_molecules), function(mn) {
      s <- tae_molecules[[mn]]
      mf <- tae_scf(s$atom, s$spin, xc, tolower(b))
      data.frame(molecule = mn, basis = b, method = m,
                 TAE_kcal = tae_value(mf$e_tot, E_atom, s$atoms), converged = mf$converged)
    }))
  }))
}))
tae_runs <- rbind(tae_runs_cc, tae_runs_aug)
c(runs = nrow(tae_runs), all_converged = all(tae_runs$converged))
```

             runs all_converged
              105             1 

``` r

tae_ref <- c(H2O = 233.14, CH4 = 420.69, O2 = 120.78)
tae_runs$error_kcal <- tae_runs$TAE_kcal - tae_ref[tae_runs$molecule]
best <- tae_runs[tae_runs$basis == "aug-cc-pVQZ", ]
wide <- reshape(best[c("method", "molecule", "TAE_kcal", "error_kcal")], idvar = "method",
                timevar = "molecule", direction = "wide")
wide$MAE <- rowMeans(abs(wide[grep("^error_kcal", names(wide))]))
knitr::kable(wide, row.names = FALSE, digits = 1,
             col.names = c("method", "TAE H₂O", "error", "TAE CH₄", "error",
                           "TAE O₂", "error", "mean |error|"))
```

| method | TAE H₂O | error | TAE CH₄ | error | TAE O₂ | error | mean \|error\| |
|:-------|--------:|------:|--------:|------:|-------:|------:|---------------:|
| HF     |   155.9 | -77.2 |   328.3 | -92.4 |   33.4 | -87.4 |           85.7 |
| SVWN   |   266.5 |  33.4 |   462.4 |  41.7 |  175.0 |  54.2 |           43.1 |
| PBE    |   234.4 |   1.2 |   420.1 |  -0.6 |  143.9 |  23.1 |            8.3 |
| TPSS   |   228.6 |  -4.5 |   424.9 |   4.2 |  126.9 |   6.2 |            5.0 |
| SCAN   |   228.9 |  -4.2 |   419.8 |  -0.9 |  127.9 |   7.1 |            4.1 |
| B3LYP  |   231.2 |  -2.0 |   421.2 |   0.5 |  124.0 |   3.2 |            1.9 |
| PBE0   |   227.2 |  -5.9 |   417.9 |  -2.8 |  124.6 |   3.8 |            4.2 |

Table 9.2: Atomisation energies (aug-cc-pVQZ, kcal/mol) and their errors
against the references of [Table 9.1](#tbl-tae-reference).

``` r

mol_label <- c(H2O = "H₂O", CH4 = "CH₄", O2 = "O₂")
tae_mol_cols <- setNames(c("#1f78b4", "#33a02c", "#e31a1c"), mol_label)
best_plot <- best[best$method != "HF", ]
best_plot$molecule <- mol_label[best_plot$molecule]
plot_method_comparison(best_plot, x = "method", y = "error_kcal",
                       colour = "molecule", reference = 0, colors = tae_mol_cols,
                       ylab = "TAE error (kcal/mol)", digits = 3)
```

Figure 9.1: Error of the atomisation energies (aug-cc-pVQZ) for each
method, in the order of Jacob’s ladder; the dashed line is zero error,
the HF errors (−77 to −92 kcal/mol) are cut off.

- **HF underbinds massively**, by 77, 92 and 87 kcal/mol: the molecule
  has more electron pairs than the atoms, and the correlation energy of
  pairs is just what HF lacks. For O₂ HF gives a quarter of the bond
  energy.
- **LDA overbinds by tens of kcal/mol** (H₂O +33, CH₄ +42, O₂ +54): its
  exchange energy is too small in magnitude, more so for the free atoms,
  whose densities are less uniform, than for the molecule, so the atoms
  come out too high. This failure kept DFT out of chemistry until the
  GGAs.
- **PBE is accurate for the single bonds** (+1.2 and -0.6 kcal/mol) but
  overbinds O₂ by 23 kcal/mol, the classic GGA error for multiple bonds
  between electronegative atoms; the meta-GGAs TPSS and SCAN reduce it
  to 6 and 7 kcal/mol.
- **Hybrids are best overall**: mean absolute errors B3LYP 1.9, PBE0
  4.2, against PBE 8.3 and SCAN 4.1 kcal/mol. None of them reaches 1
  kcal/mol for all three molecules; PBE0 and the meta-GGAs underbind
  water by 4–6 kcal/mol.

### 9.3 Basis-set convergence: DFT against CCSD(T)

The same atomisation energies with frozen-core CCSD(T) (UHF reference
for the open shells) with cc-pVTZ and cc-pVQZ, about 40 s:

``` r

# frozen-core CCSD(T) with cc-pVTZ and cc-pVQZ, and the two-point
# extrapolation of the correlation part (X^-3, Helgaker et al.)
ccsdt_energy <- function(atom, spin, basis, frozen) {
  mf <- tae_scf(atom, spin, "HF", basis)
  ccsd <- cc$CCSD(mf, frozen = frozen)
  ccsd$kernel()
  c(E_HF = mf$e_tot, E_corr = ccsd$e_corr + ccsd$ccsd_t())
}
tae_cc <- do.call(rbind, lapply(c("cc-pVTZ", "cc-pVQZ"), function(b) {
  E_atom <- t(sapply(names(atom_spin), function(a)
    ccsdt_energy(a, atom_spin[[a]], tolower(b), n_core[[a]])))
  do.call(rbind, lapply(names(tae_molecules), function(mn) {
    s <- tae_molecules[[mn]]
    fz <- as.integer(sum(n_core[names(s$atoms)] * s$atoms))
    E <- ccsdt_energy(s$atom, s$spin, tolower(b), fz)
    data.frame(molecule = mn, basis = b,
               TAE_HF = tae_value(E[["E_HF"]], E_atom[, "E_HF"], s$atoms),
               TAE_corr = tae_value(E[["E_corr"]], E_atom[, "E_corr"], s$atoms))
  }))
}))
tae_cc$TAE_kcal <- tae_cc$TAE_HF + tae_cc$TAE_corr
tae_cbs <- do.call(rbind, lapply(names(tae_molecules), function(mn) {
  x <- tae_cc[tae_cc$molecule == mn, ]
  data.frame(molecule = mn, basis = "CBS (TZ/QZ)",
             TAE_HF = x$TAE_HF[x$basis == "cc-pVQZ"],
             TAE_corr = cbs_extrapolate(c(x$TAE_corr[x$basis == "cc-pVTZ"],
                                          x$TAE_corr[x$basis == "cc-pVQZ"]), X = c(3, 4)),
             TAE_kcal = NA)
}))
tae_cbs$TAE_kcal <- tae_cbs$TAE_HF + tae_cbs$TAE_corr
tae_cc <- rbind(tae_cc, tae_cbs)
tae_cc
```

      molecule       basis    TAE_HF TAE_corr TAE_kcal
    1      H2O     cc-pVTZ 154.21120 70.82171 225.0329
    2      CH4     cc-pVTZ 327.93268 85.02366 412.9563
    3       O2     cc-pVTZ  32.41441 81.21645 113.6309
    4      H2O     cc-pVQZ 155.37503 74.50538 229.8804
    5      CH4     cc-pVQZ 328.27010 88.75002 417.0201
    6       O2     cc-pVQZ  33.14031 84.05236 117.1927
    7      H2O CBS (TZ/QZ) 155.37503 77.19346 232.5685
    8      CH4 CBS (TZ/QZ) 328.27010 91.46925 419.7393
    9       O2 CBS (TZ/QZ)  33.14031 86.12181 119.2621

The correlation energy converges slowly with the basis, as $`X^{-3}`$ in
the cardinal number $`X`$ (3 for TZ, 4 for QZ); the two-point formula
$`E_\infty = (4^3 E_Q - 3^3 E_T)/(4^3 - 3^3)`$ extrapolates the
correlation part of the atomisation energy, while the HF part is taken
from cc-pVQZ.

``` r

conv <- rbind(tae_runs[tae_runs$method %in% c("PBE", "B3LYP"), c("molecule", "basis", "method", "TAE_kcal")],
              data.frame(molecule = tae_cc$molecule, basis = tae_cc$basis, method = "CCSD(T)",
                         TAE_kcal = tae_cc$TAE_kcal))
conv$error_kcal <- conv$TAE_kcal - tae_ref[conv$molecule]
conv$basis <- factor(conv$basis, levels = c("cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "aug-cc-pVTZ",
                                            "aug-cc-pVQZ", "CBS (TZ/QZ)"))
conv_plot <- transform(conv, molecule = mol_label[molecule])
plot_method_comparison(conv_plot, x = "basis", y = "error_kcal", colour = "method",
                       panel = "molecule", reference = 0, colors = method_cols,
                       ylab = "TAE error (kcal/mol)", digits = 3, ncol = 3)
```

Figure 9.2: Error of the atomisation energies against the basis set for
PBE, B3LYP and frozen-core CCSD(T) (with its TZ/QZ extrapolation);
dashed line: zero error.

- **DFT converges fast once diffuse functions are there.** From cc-pVTZ
  to aug-cc-pVQZ PBE and B3LYP change by up to 3.0 kcal/mol, almost all
  of it in water, whose oxygen lone pairs need diffuse functions;
  aug-cc-pVTZ is within 0.8 kcal/mol of aug-cc-pVQZ for all three
  molecules.
- **CCSD(T) converges slowly**: with cc-pVTZ it is 8, 8 and 7 kcal/mol
  too low, worse than B3LYP in the same basis, and still 3–4 kcal/mol
  too low with cc-pVQZ. The extrapolation brings it to -0.6, -1.0 and
  -1.5 kcal/mol; the rest is mostly core correlation (frozen here; 0.4,
  1.2 and 0.2 kcal/mol in W4) and, for O₂, excitations beyond (T).

### 9.4 The HF part depends on the reference

The W4 breakdown has an SCF part of 160.02 (H₂O), 331.51 (CH₄) and 26.78
kcal/mol (O₂), computed with restricted open-shell (ROHF) atoms and O₂.
The unrestricted HF of this example gives a different split:

``` r

rohf_E <- function(atom, spin) {
  mol <- pyscf_M(atom = atom, basis = "cc-pvqz", spin = spin, verbose = 0L)
  mf <- if (spin == 0L) scf_RHF(mol) else scf_ROHF(mol)
  mf$level_shift <- 0.2
  mf$kernel()
  mf$level_shift <- 0
  mf$kernel(mf$make_rdm1())
  mf$e_tot
}
E_atom_ro <- sapply(names(atom_spin), function(a) rohf_E(a, atom_spin[[a]]))
rohf_tab <- data.frame(
  molecule = names(tae_molecules),
  UHF = sapply(names(tae_molecules), function(mn) tae_runs$TAE_kcal[tae_runs$method == "HF" &
                 tae_runs$basis == "cc-pVQZ" & tae_runs$molecule == mn]),
  ROHF = sapply(names(tae_molecules), function(mn) {
    s <- tae_molecules[[mn]]
    tae_value(rohf_E(s$atom, s$spin), E_atom_ro, s$atoms)
  }),
  W4_SCF = c(160.02, 331.51, 26.78))
knitr::kable(rohf_tab, row.names = FALSE, digits = 2,
             col.names = c("molecule", "UHF", "ROHF", "W4 SCF part"))
```

| molecule |    UHF |   ROHF | W4 SCF part |
|:---------|-------:|-------:|------------:|
| H2O      | 155.38 | 159.42 |      160.02 |
| CH4      | 328.27 | 331.41 |      331.51 |
| O2       |  33.14 |  26.55 |       26.78 |

Table 9.3: HF part of the atomisation energies (cc-pVQZ, kcal/mol) with
unrestricted (UHF) and restricted open-shell (ROHF) atoms and O₂,
against the W4 SCF components.

ROHF reproduces the W4 SCF parts to within 0.6 kcal/mol. With UHF the
open-shell atoms lower their energy by spin polarisation, which reduces
the HF atomisation energies of water and methane by 3–4 kcal/mol; for
O₂, whose molecule is itself an open shell and gains more (22.6 mEh,
example 8), it increases. The totals hardly notice: the UHF-based
CCSD(T)/CBS values of this example differ from the ROHF-based W4 valence
CCSD(T) sums (SCF + CCSD + (T): 232.63, 419.49 and 120.01 kcal/mol) by
at most 0.7 kcal/mol; the correlation part makes up the difference in
the HF part. The split of a binding energy into an “HF part” and a
“correlation part” depends on the reference; only the total is an
observable.

**Summary of the example.** Atomisation energies sort the functionals as
Jacob’s ladder promises, from the LDA’s overbinding of tens of kcal/mol
through GGAs that are good for single bonds but not for O₂ to hybrids
with errors of a few kcal/mol; no functional here reaches chemical
accuracy for all three molecules. DFT needs only a triple-zeta basis,
while CCSD(T) needs quadruple zeta and extrapolation to be better than
B3LYP; with them it agrees with the W4 references to 0.6–1.5 kcal/mol,
the rest being core correlation and higher excitations.

## 10 Excited states: TDDFT for formaldehyde

### 10.1 Linear response with a functional

The post-HF page computes the excited states of formaldehyde with CIS,
TDHF and EOM-CCSD, and explains the states (n→π\*, π→π\*, Rydberg),
their symmetry labels and the absorption spectrum. **Time-dependent
DFT** (TDDFT) is the DFT counterpart of TDHF: the linear response of the
Kohn-Sham ground state to a weak oscillating field (Runge and Gross
1984; Casida 1995). It solves the same matrix problem,
``` math
\begin{pmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{B} & \mathbf{A} \end{pmatrix}
\begin{pmatrix} \mathbf{X} \\ \mathbf{Y} \end{pmatrix}
= \omega \begin{pmatrix} \mathbf{1} & \mathbf{0} \\ \mathbf{0} & \mathbf{-1} \end{pmatrix}
\begin{pmatrix} \mathbf{X} \\ \mathbf{Y} \end{pmatrix},
\qquad
A_{ia,jb} = (\varepsilon_a - \varepsilon_i)\,\delta_{ij}\delta_{ab} + 2(ia|jb)
          + (ia|f_\text{xc}|jb) - c_x (ij|ab),
```
with Kohn-Sham orbital energies, the Coulomb term, the
**exchange-correlation kernel**
$`f_\text{xc} = \delta^2 E_\text{xc}/\delta\rho^2`$ (here for singlets)
and the fraction $`c_x`$ of exact exchange (0 for a GGA, 0.20 for B3LYP,
distance-dependent for the range-separated hybrids). The kernel is taken
from the ground-state functional at the same instant (the **adiabatic
approximation**), so it has no memory and no frequency dependence.
Setting $`\mathbf B = 0`$ gives the **Tamm-Dancoff approximation** (TDA,
`mf$TDA()`), which for HF is CIS.

Two new functionals appear here: **CAM-B3LYP** (Yanai, Tew and Handy
2004) and **ωB97X** (Chai and Head-Gordon 2008) are *range-separated*
hybrids. They split the electron repulsion into a short-range part,
treated mostly with the functional, and a long-range part with much more
exact exchange (65 % in CAM-B3LYP, 100 % in ωB97X), which gives the
exchange potential the correct $`-1/r`$ decay far from the molecule
(example 2).

The geometry is that of the post-HF page; the basis is aug-cc-pVTZ,
which the Rydberg states need. The references are **theoretical best
estimates** (TBE) of Loos and co-workers (2018), extrapolated full CI in
the same basis, at a slightly different geometry (their C=O is 1.208 Å):

``` r

# Formaldehyde as on the post-HF page: C=O 1.205 Å, C-H 1.101 Å,
# H-C-H 116.3°, in the yz plane with C=O along z
h2co <- local({
  hch <- 116.3 * pi / 180
  y <- 1.101 * sin(hch / 2); z <- -1.101 * cos(hch / 2)
  sprintf("C 0 0 0; O 0 0 1.205; H 0 %.6f %.6f; H 0 %.6f %.6f", y, z, -y, z)
})
mol_h2co <- pyscf_M(atom = h2co, basis = "aug-cc-pvtz", symmetry = TRUE, verbose = 0L)
td_methods <- c(CIS = "HF", TDHF = "HF", PBE = "pbe", B3LYP = "b3lyp", PBE0 = "pbe0",
                "CAM-B3LYP" = "camb3lyp", "ωB97X" = "wb97x")
# Theoretical best estimates (Loos et al. 2018; exFCI/aug-cc-pVTZ, frozen
# core, at their CC3 geometry), eV
tbe <- data.frame(
  state = c("1A2 n→π*", "1B2 n→3s", "1A1 π→π*", "3A2 n→π*", "3B2 n→3s", "3A1 π→π*"),
  spin = rep(c("singlet", "triplet"), each = 3), symmetry = rep(c("A2", "B2", "A1"), 2),
  character = rep(c("n→π*", "n→Ryd", "π→π*"), 2),
  TBE_eV = c(3.98, 7.23, 9.43, 3.58, 7.06, 6.06))

# Excited states of one method: 8 singlets, the lowest 4 A1 singlets
# (where π→π* is) and 6 triplets; tda = TRUE uses the Tamm-Dancoff
# approximation (CIS for HF). Only tables are returned (cacheable).
td_states <- function(method, xc, tda = method == "CIS") {
  mf <- if (xc == "HF") scf_RHF(mol_h2co) else { k <- dft_RKS(mol_h2co); k$xc <- xc; k }
  mf$conv_tol <- 1e-10
  mf$kernel()
  run <- function(singlet, n, wfnsym = NULL) {
    td <- if (tda) mf$TDA() else if (xc == "HF") mf$TDHF() else mf$TDDFT()
    td$singlet <- singlet
    td$nstates <- as.integer(n)
    if (!is.null(wfnsym)) td$wfnsym <- wfnsym
    td$kernel()
    excitation_table(td)
  }
  tab <- rbind(run(TRUE, 8), run(TRUE, 4, "A1"), run(FALSE, 6))
  tab <- tab[!duplicated(round(tab$energy_Eh, 7)), ]          # A1 states found twice
  tab$method <- method
  list(states = tab, homo_ev = -mf$mo_energy[sum(mf$mo_occ > 0)] * 27.211386)
}
knitr::kable(tbe, col.names = c("state", "spin", "symmetry", "character", "TBE (eV)"))
```

| state     | spin    | symmetry | character | TBE (eV) |
|:----------|:--------|:---------|:----------|---------:|
| 1A2 n→π\* | singlet | A2       | n→π\*     |     3.98 |
| 1B2 n→3s  | singlet | B2       | n→Ryd     |     7.23 |
| 1A1 π→π\* | singlet | A1       | π→π\*     |     9.43 |
| 3A2 n→π\* | triplet | A2       | n→π\*     |     3.58 |
| 3B2 n→3s  | triplet | B2       | n→Ryd     |     7.06 |
| 3A1 π→π\* | triplet | A1       | π→π\*     |     6.06 |

[`excitation_table()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_table.md)
(the state labels of the post-HF page as a function) gives for each
state its energy, oscillator strength, symmetry, dominant excitation
$`i \to a`$ and the **valence weight** of the excited electron. The
Rydberg states are those with a valence weight below 0.4; in aug-cc-pVTZ
the 3s orbital mixes a little with the C–H σ\* orbitals, so the 0.3 of
the post-HF page (aug-cc-pVDZ) is too low here. The calculations take
about two minutes per group of methods and are cached:

``` r

td_a <- lapply(c("CIS", "TDHF", "PBE", "B3LYP"), function(m) td_states(m, td_methods[[m]]))
```

``` r

td_b <- lapply(c("PBE0", "CAM-B3LYP"), function(m) td_states(m, td_methods[[m]]))
```

``` r

td_c <- list(td_states("ωB97X", td_methods[["ωB97X"]]),
             td_states("B3LYP (TDA)", "b3lyp", tda = TRUE))
```

### 10.2 The reference states

``` r

td_all <- c(td_a, td_b, td_c)
states <- do.call(rbind, lapply(td_all, `[[`, "states"))
homo <- setNames(sapply(td_all, `[[`, "homo_ev"), sapply(td_all, function(r) r$states$method[1]))
occ_name <- function(i, irr) ifelse(i == 8, "n", ifelse(irr == "B1", "π", "σ"))   # orbital 8: the HOMO n
states$character <- paste0(occ_name(states$from, states$from_irrep), "→",
                           ifelse(states$valence_weight < 0.4, "Ryd",
                                  ifelse(states$to_irrep == "B1", "π*", "σ*")))
pick_state <- function(m, sp, sy, ch) {
  x <- states[states$method == m & states$spin == sp & states$symmetry == sy & states$character == ch, ]
  if (nrow(x)) min(x$energy_ev) else NA
}
td_names <- unique(states$method)
sel <- sapply(td_names, function(m) mapply(pick_state, m, tbe$spin, tbe$symmetry, tbe$character))
rownames(sel) <- tbe$state
td_tab <- data.frame(state = tbe$state, sel, TBE = tbe$TBE_eV, check.names = FALSE)
mae_td <- colMeans(abs(sel - tbe$TBE_eV))
knitr::kable(rbind(td_tab, data.frame(state = "MAE", t(mae_td), TBE = NA, check.names = FALSE)),
             digits = 2, row.names = FALSE)
```

| state     |  CIS | TDHF |  PBE | B3LYP | PBE0 | CAM-B3LYP | ωB97X | B3LYP (TDA) |  TBE |
|:----------|-----:|-----:|-----:|------:|-----:|----------:|------:|------------:|-----:|
| 1A2 n→π\* | 4.59 | 4.42 | 3.81 |  3.94 | 3.95 |      3.93 |  3.98 |        3.96 | 3.98 |
| 1B2 n→3s  | 8.58 | 8.57 | 5.82 |  6.48 | 6.73 |      6.88 |  7.32 |        6.48 | 7.23 |
| 1A1 π→π\* | 9.75 | 9.26 | 9.24 |  9.37 | 9.37 |      9.36 |  9.52 |        9.65 | 9.43 |
| 3A2 n→π\* | 3.77 | 3.43 | 3.07 |  3.21 | 3.15 |      3.20 |  3.32 |        3.29 | 3.58 |
| 3B2 n→3s  | 8.22 | 8.99 | 5.66 |  6.36 | 6.53 |      6.74 |  7.15 |        6.37 | 7.06 |
| 3A1 π→π\* | 4.94 | 2.10 | 5.77 |  5.45 | 5.24 |      5.37 |  5.49 |        5.86 | 6.06 |
| MAE       | 0.79 | 1.33 | 0.66 |  0.42 | 0.40 |      0.31 |  0.18 |        0.36 |   NA |

Table 10.1: Vertical excitation energies of formaldehyde (aug-cc-pVTZ,
eV) for the states of the reference table, against the theoretical best
estimates; MAE: mean absolute error over the six states.

``` r

err_long <- do.call(rbind, lapply(td_names, function(m)
  data.frame(method = m, state = tbe$state, error_eV = sel[, m] - tbe$TBE_eV)))
state_cols <- c("1A2 n→π*" = "#1f78b4", "1B2 n→3s" = "#33a02c", "1A1 π→π*" = "#e31a1c",
                "3A2 n→π*" = "#a6cee3", "3B2 n→3s" = "#b2df8a", "3A1 π→π*" = "#fb9a99")
plot_method_comparison(err_long, x = "method", y = "error_eV", colour = "state",
                       reference = 0, colors = state_cols, lines = FALSE,
                       ylab = "error (eV)", digits = 3)
```

Figure 10.1: Error of the vertical excitation energies of formaldehyde
(aug-cc-pVTZ) against the theoretical best estimates, for each method;
dashed line: zero error.

- **The n→π\* state is easy for every functional**: from 3.81 to 3.98 eV
  against 3.98 eV, closer than CIS (+0.61 eV) and TDHF (+0.44 eV).
  Kohn-Sham orbital energy differences are already a good first
  approximation for a valence excitation, because occupied and virtual
  Kohn-Sham orbitals feel the same potential; HF virtual orbitals feel
  one electron more and lie too high.
- **The Rydberg state shows the functional’s long-range behaviour.** The
  n→3s singlet comes 1.4 eV too low with PBE, 0.8 eV with B3LYP, 0.35 eV
  with CAM-B3LYP and is right with ωB97X (+0.09 eV); the next section
  explains why.
- **The π→π\* state**, mixed with Rydberg states, is within 0.19 eV for
  all functionals.
- **Triplets are too low with every functional**: the n→π\* triplet by
  0.26 to 0.51 eV, the π→π\* triplet by up to 0.8 eV. TDHF puts the
  π→π\* triplet at 2.10 eV, the triplet instability of the post-HF page.
- Overall the range-separated hybrids are best (MAE ωB97X 0.18 eV,
  CAM-B3LYP 0.31 eV), followed by the global hybrids (0.40, 0.42) and
  PBE (0.66); CIS and TDHF are the least accurate.

### 10.3 Rydberg states and the Kohn-Sham ionisation threshold

A Rydberg electron moves far from the molecule, in the $`-1/r`$
potential of the cation. Example 2 showed that the exchange-correlation
potential of a GGA decays exponentially instead, and that its HOMO
energy is far above $`-\text{IE}`$. In such a potential the Kohn-Sham
orbitals above $`\varepsilon_\text{HOMO} = -6.2`$ eV (PBE) are not bound
at all: the Rydberg series of formaldehyde, which in reality converges
to the ionisation energy of 10.88 eV, has nowhere to live, and the TDDFT
Rydberg states pile up near $`-\varepsilon_\text{HOMO}`$, most of them
in a continuum that a finite basis turns into a few discrete states.
Exact exchange restores part of the $`-1/r`$ tail: 20 % in B3LYP, 65 %
at long range in CAM-B3LYP and all of it in ωB97X, whose
$`-\varepsilon_\text{HOMO}`$ comes close to the ionisation energy.

``` r

ryd_long <- rbind(
  data.frame(method = dft_m, quantity = "n→3s excitation energy", value = sel["1B2 n→3s", dft_m]),
  data.frame(method = dft_m, quantity = "−ε(HOMO)", value = unname(homo[dft_m])))
plot_method_comparison(ryd_long, x = "method", y = "value", colour = "quantity",
                       reference = data.frame(value = c(7.23, 10.88),
                                              label = c("n→3s, TBE", "ionisation energy")),
                       colors = c("n→3s excitation energy" = "#33a02c", "−ε(HOMO)" = "#6a3d9a"),
                       ylab = "energy (eV)", digits = 3)
```

Figure 10.2: The n→3s Rydberg singlet of formaldehyde (aug-cc-pVTZ) and
minus the HOMO energy for each functional; dashed lines: the theoretical
best estimate of the n→3s state (7.23 eV) and the vertical ionisation
energy (10.88 eV).

For PBE the n→3s state lies 0.43 eV below $`-\varepsilon_\text{HOMO}`$,
and 6 of its other Rydberg singlets found here lie above it, in the
Kohn-Sham continuum. With ωB97X $`-\varepsilon_\text{HOMO}`$ is 10.34 eV
and the n→3s state comes out right. The valence states (n→π\*, π→π\*)
are compact and hardly notice the long-range potential, which is why all
functionals agree on them.

### 10.4 Triplets and the Tamm-Dancoff approximation

``` r

trip <- tbe$spin == "triplet"
knitr::kable(data.frame(state = tbe$state[trip], TDHF = sel[trip, "TDHF"], CIS = sel[trip, "CIS"],
                        B3LYP = sel[trip, "B3LYP"], "B3LYP (TDA)" = sel[trip, "B3LYP (TDA)"],
                        TBE = tbe$TBE_eV[trip], check.names = FALSE),
             digits = 2, row.names = FALSE)
```

| state     | TDHF |  CIS | B3LYP | B3LYP (TDA) |  TBE |
|:----------|-----:|-----:|------:|------------:|-----:|
| 3A2 n→π\* | 3.43 | 3.77 |  3.21 |        3.29 | 3.58 |
| 3B2 n→3s  | 8.99 | 8.22 |  6.36 |        6.37 | 7.06 |
| 3A1 π→π\* | 2.10 | 4.94 |  5.45 |        5.86 | 6.06 |

Table 10.2: Triplet excitation energies of formaldehyde (aug-cc-pVTZ,
eV) with full linear response and with the Tamm-Dancoff approximation
(CIS is TDA for HF).

The π→π\* triplet of a C=O or C=C double bond is close to a **triplet
instability** of the ground state: a spin-polarised solution of lower
energy almost exists. Full linear response (TDHF, and to a smaller
extent TDDFT) then pulls the triplet energy down, to 2.10 eV for TDHF
and 5.45 eV for B3LYP. The Tamm-Dancoff approximation drops the coupling
to de-excitations ($`\mathbf B`$) that causes this: CIS gives 4.94 eV
instead of the TDHF value, and TDA-B3LYP 5.86 eV instead of 5.45 eV,
both closer to the reference 6.06 eV. For the singlets TDA and full
TDDFT agree within 0.28 eV here; TDA is the usual choice for triplets
and for excited-state geometry optimisation.

### 10.5 The absorption spectrum

[`plot_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md)
draws several spectra in one plot, with reference lines. The singlet
sticks of PBE, B3LYP and ωB97X are broadened with Gaussians of 0.3 eV
(full width at half maximum); the dashed lines mark the three reference
singlets. Only the lowest singlets are computed (nine or ten per
method), so the spectra are complete only up to about 9.5 eV.

``` r

spec <- lapply(c(PBE = "PBE", B3LYP = "B3LYP", "ωB97X" = "ωB97X"), function(m) {
  x <- states[states$method == m & states$spin == "singlet", ]
  td_spectrum(data.frame(energy = x$energy_Eh, f = x$f), fwhm = 0.3, range = c(3, 10.5))
})
plot_spectrum(spec, colors = c(PBE = method_cols[["PBE"]], B3LYP = method_cols[["B3LYP"]],
                               "ωB97X" = "#1b9e77"),
              reference = data.frame(value = tbe$TBE_eV[1:3], label = tbe$state[1:3]))
```

Figure 10.3: Absorption spectra of formaldehyde (aug-cc-pVTZ singlets,
Gaussian broadening 0.3 eV) from PBE, B3LYP and ωB97X; dashed lines:
theoretical best estimates of the n→π\* (dark), n→3s and π→π\* states.

The PBE spectrum starts with its n→3s Rydberg band at 5.82 eV, 1.4 eV
below the reference; ωB97X puts it at 7.32 eV, where the reference is.
The n→π\* state has $`f = 0`$ in every method (it is symmetry-forbidden,
post-HF page): its weak observed band comes from vibrations, which these
vertical calculations do not include.

**Summary of the example.** TDDFT gives valence excitations such as
n→π\* and π→π\* of formaldehyde within about 0.2 eV with any of these
functionals, at the cost of a TDHF calculation. Its weak points follow
from the ground-state functional: Rydberg states are far too low when
the exchange-correlation potential lacks the $`-1/r`$ tail (GGAs, and
partly the global hybrids), and range-separated hybrids repair this;
triplets come out too low, and the Tamm-Dancoff approximation protects
them from the triplet instability.

## Session information

``` r

cat(sprintf("PySCF %s, R %s, Ouroboros %s, RPySCF %s\n",
            pyscf_version(), getRversion(),
            packageVersion("Ouroboros"), packageVersion("RPySCF")))
```

    PySCF 2.15.0, R 4.5.3, Ouroboros 0.1.0, RPySCF 0.0.1
