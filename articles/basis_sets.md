# Basis sets: from Slater functions to Gaussian families, cost and accuracy

Every HF, DFT or post-HF calculation on the companion pages starts with
a choice of **basis set**: the fixed set of functions, centred on the
atoms, from which the molecular orbitals are built as linear
combinations (LCAO), $`\phi_i = \sum_\mu C_{\mu i}\,\chi_\mu`$. The
method decides how the coefficients $`C_{\mu i}`$ are found. The basis
decides what shapes the orbitals can take at all. This page has two
parts.

**Part 1: Slater and Gaussian functions.**

1.  [Slater and Gaussian functions](#sec-sto-gto): the two function
    types, the cusp at the nucleus and the tail, and why Gaussians are
    used anyway (the Gaussian product theorem).
2.  [Fitting a Slater function with Gaussians](#sec-sto-ng): the STO-nG
    idea, a least-squares fit done in R, and how it compares with
    PySCF’s STO-3G and STO-6G.
3.  [The hydrogen atom](#sec-h-atom): what the fit means for the energy,
    and the local energy near the nucleus.
4.  [2s and 2p functions, shared exponents](#sec-sp-shells): the STO-3G
    “sp shells” of oxygen, and where the 2s node comes from.

**Part 2: Gaussian basis-set families.**

5.  [The anatomy of a basis set](#sec-anatomy): minimal, split-valence,
    polarisation and diffuse functions; [the Pople, Dunning, Karlsruhe
    and Jensen families](#sec-families); how to read a basis-set name.
6.  [Basis functions and orbitals in 3D](#sec-functions-3d): the d basis
    functions of chromium in Cr(CO)₆ next to the real d orbitals built
    from them; then what polarisation functions do to the density, bond
    angle and dipole moment of water.
7.  [Cost and accuracy](#sec-cost): the energy error against the number
    of functions for 19 basis sets, and the time an SCF takes.
8.  [Which basis for which task](#sec-recommendations): a table of
    starting points, effective core potentials for heavy elements, and
    rules of thumb.

The 3D views are NGLVieweR widgets: drag to rotate, scroll to zoom,
right drag to rotate in the screen plane, and press `r` (after a click
on the viewer) to reset the view. The graphs are plotly: hover for
values, drag to zoom, double-click to reset. R code is shown in
blue-edged blocks, its printed output in yellow-edged blocks, and the
narrative as plain text.

Units: energies are in Hartree (Eh, the atomic unit that PySCF returns;
1 Eh = 1000 mEh = 27.2114 eV). Molecular geometries are in Ångström (Å).
Basis-set exponents are tabulated in atomic units, so in radial plots
the distance from the nucleus $`r`$ is in **bohr** ($`a_0`$ = 0.529 Å).
Slater exponents $`\zeta`$ are then in bohr⁻¹, Gaussian exponents
$`\alpha`$ in bohr⁻², and radial functions in bohr⁻³ᐟ².

``` r

library(RPySCF)      # PySCF from R
library(Ouroboros)   # basis-set helpers, plots and viewers
library(plotly)
library(ggplot2)

scf <- pyscf_import("scf")

# Ouroboros plot functions return ggplot2 figures for papers; here, on a
# web page, they return interactive plotly versions instead
options(Ouroboros.interactive = TRUE)

# Water near its experimental geometry (Å), as on the HF, post-HF and DFT pages
water <- "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692"
```

## 1 Slater and Gaussian functions

### 1.1 Two kinds of atomic function

A basis function on an atom is a radial function times a spherical
harmonic, $`\chi(\mathbf r) = R(r)\,Y_{lm}(\theta, \varphi)`$. The
angular part is the familiar s, p, d, … shape. The basis-set question is
about the **radial part** $`R(r)`$. Two forms are used:

``` math
R^\text{STO}_{n}(r) = N\, r^{\,n-1} e^{-\zeta r}
\qquad\text{(Slater-type orbital, STO)}
```

``` math
R^\text{GTO}_{l}(r) = N\, r^{\,l} e^{-\alpha r^2}
\qquad\text{(Gaussian-type orbital, GTO)}
```

The constant $`N`$ normalises the function,
$`\int_0^\infty R(r)^2\, r^2\, dr = 1`$. The Slater form is the shape of
the exact hydrogen-atom orbitals: hydrogen 1s is $`R = 2e^{-r}`$, an STO
with $`\zeta = 1`$. The Gaussian has the “wrong” $`r^2`$ in the
exponent.

[`sto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
and
[`gto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
build normalised radial functions, and
[`plot_radial_functions()`](https://akihav-utu.github.io/Ouroboros/reference/plot_radial_functions.md)
draws them. Here the Slater 1s function with $`\zeta = 1`$ is drawn with
the one Gaussian that resembles it most ($`\alpha = 0.2709`$; section
[2](#sec-sto-ng) shows where this number comes from):

``` r

sto <- sto_function(zeta = 1, n = 1)
gto <- gto_function(exponent = 0.2709498)
pair <- list("Slater 1s, zeta = 1" = sto, "one Gaussian, alpha = 0.2709" = gto)
sto
```

    <radial_function> STO 1s, zeta = 1
      R(r) = 2 r^0 exp(-1 r)

``` r

gto
```

    <radial_function> GTO s, 1 primitive
      exponent coefficient
     0.2709498           1

``` r

plot_radial_functions(pair)
```

Figure 1.1: Radial function R(r) of the Slater 1s function with ζ = 1
(the exact hydrogen 1s) and of the single Gaussian closest to it in the
least-squares sense (α = 0.2709 bohr⁻²).

The radial probability density $`r^2R(r)^2`$ (the probability of finding
the electron between $`r`$ and $`r + dr`$) shows where the electron is.
For the Slater function it peaks at $`r = 1/\zeta`$ = 1 bohr, the Bohr
radius:

``` r

plot_radial_functions(pair, quantity = "density")
```

Figure 1.2: Radial probability density r²R(r)² of the two functions of
[Figure 1.1](#fig-sto-vs-gto); the Slater density peaks at r = 1/ζ = 1
bohr.

### 1.2 Two defects of a Gaussian: the cusp and the tail

[Figure 1.1](#fig-sto-vs-gto) and [Figure 1.2](#fig-sto-vs-gto-density)
show two regions where one Gaussian cannot follow the Slater function
([Table 1.1](#tbl-cusp-tail)).

1.  **At the nucleus.** The exact wave function has a *cusp*: a finite,
    negative slope at $`r = 0`$. For an s orbital of nuclear charge
    $`Z`$, Kato’s cusp condition gives $`R'(0)/R(0) = -Z`$. A Slater
    function has $`R'(0)/R(0) = -\zeta`$, the cusp of a charge
    $`\zeta`$. Every Gaussian is flat at the nucleus, $`R'(0) = 0`$,
    whatever its exponent.
2.  **Far from the nucleus.** The exact orbital decays as
    $`e^{-\zeta r}`$. A Gaussian decays as $`e^{-\alpha r^2}`$, which is
    far too fast: at 10 bohr the single Gaussian above is smaller than
    the Slater function by a factor of about $`6 \times 10^{7}`$.

``` r

slope_at_0 <- function(f, h = 1e-6) (radial_values(f, h) - radial_values(f, 0)) / h / radial_values(f, 0)
r_far <- c(2, 5, 10)
knitr::kable(data.frame(
  quantity = c("R'(0)/R(0) (bohr^-1)", sprintf("R(%g bohr)", r_far)),
  Slater   = signif(c(slope_at_0(sto), radial_values(sto, r_far)), 4),
  Gaussian = signif(c(slope_at_0(gto), radial_values(gto, r_far)), 4),
  ratio    = c(NA, signif(radial_values(sto, r_far) / radial_values(gto, r_far), 3))),
  col.names = c("quantity", "Slater", "Gaussian", "Slater / Gaussian"))
```

| quantity             |     Slater |   Gaussian | Slater / Gaussian |
|:---------------------|-----------:|-----------:|------------------:|
| R’(0)/R(0) (bohr^-1) | -1.0000000 | -0.0000003 |                NA |
| R(2 bohr)            |  0.2707000 |  0.3210000 |          8.43e-01 |
| R(5 bohr)            |  0.0134800 |  0.0010850 |          1.24e+01 |
| R(10 bohr)           |  0.0000908 |  0.0000000 |          5.60e+07 |

Table 1.1: The cusp and the tail: logarithmic slope at the nucleus and
values far from it for the two functions of
[Figure 1.1](#fig-sto-vs-gto).

Both defects matter chemically. The cusp region carries a large part of
the kinetic and nuclear-attraction energy (section [3](#sec-h-atom)).
The tail decides how an atom interacts at long range, and describes
anions and diffuse excited states (Part 2: diffuse functions).

### 1.3 Why Gaussians anyway: the Gaussian product theorem

The **Gaussian product theorem**: the product of two Gaussians on
different centres $`A`$ and $`B`$ is one Gaussian on a point $`P`$
between them,

``` math
e^{-a|\mathbf r - \mathbf A|^2}\, e^{-b|\mathbf r - \mathbf B|^2}
 = K\, e^{-(a+b)|\mathbf r - \mathbf P|^2},
\qquad
\mathbf P = \frac{a\mathbf A + b\mathbf B}{a + b},
\qquad
K = e^{-\frac{ab}{a+b}|\mathbf A - \mathbf B|^2}.
```

Electron-repulsion integrals $`(\mu\nu|\lambda\sigma)`$ involve four
functions on up to four atoms. With Gaussians each pair $`\mu\nu`$
collapses to one Gaussian, so every integral becomes a two-centre
integral with a closed formula. A product of two Slater functions on
different centres has no such simple form, and STO integrals need slow
numerical work. The code checks the theorem along the line through both
centres (the identity holds in 3D; on this line
$`|\mathbf r - \mathbf A| = |x - A|`$):

``` r

a <- 0.8; A <- -1      # exponent and centre of the first Gaussian (bohr)
b <- 0.4; B <- 1.2     # and of the second
x <- seq(-4, 4.5, length.out = 400)
P <- (a * A + b * B) / (a + b)
K <- exp(-a * b / (a + b) * (A - B)^2)
product <- exp(-a * (x - A)^2) * exp(-b * (x - B)^2)
one_gaussian <- K * exp(-(a + b) * (x - P)^2)
c(P = P, K = K, max_difference = max(abs(product - one_gaussian)))
```

                 P              K max_difference
     -2.666667e-01   2.750873e-01   1.942890e-16 

The same product for two Slater functions with exponents $`a`$ and $`b`$
is a two-centred shape with a kink at each nucleus and a flat stretch
between them. It is not an exponential around any single point
([Figure 1.3](#fig-gaussian-product)):

``` r

gp <- rbind(
  data.frame(panel = "Gaussians", curve = "first",  x = x, y = exp(-a * (x - A)^2)),
  data.frame(panel = "Gaussians", curve = "second", x = x, y = exp(-b * (x - B)^2)),
  data.frame(panel = "Gaussians", curve = "product", x = x, y = product),
  data.frame(panel = "Slater functions", curve = "first",  x = x, y = exp(-a * abs(x - A))),
  data.frame(panel = "Slater functions", curve = "second", x = x, y = exp(-b * abs(x - B))),
  data.frame(panel = "Slater functions", curve = "product", x = x,
             y = exp(-a * abs(x - A)) * exp(-b * abs(x - B))))
gp$text <- sprintf("%s<br>x = %.2f bohr<br>value = %.4f", gp$curve, gp$x, gp$y)
p <- ggplot(gp, aes(x, y, colour = curve, group = curve, text = text)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = c(A, B), colour = "grey70", linetype = "dotted") +
  facet_wrap(~panel, ncol = 1) +
  scale_colour_manual(values = c(first = "#1b9e77", second = "#7570b3", product = "#d95f02")) +
  labs(x = "x along the line through both centres (bohr)", y = "value", colour = NULL) +
  theme_minimal()
ggplotly(p, tooltip = "text")
```

Figure 1.3: Products of two functions on different centres, along the
line through both (dotted: the centres). Top: two Gaussians and their
product, itself one Gaussian centred at P. Bottom: two Slater functions
and their product, with a kink at each nucleus.

The number of these integrals grows as the fourth power of the number of
basis functions. Even water in a medium-size basis has over a million
unique ones, which is why their cost decides the form of the functions:

``` r

n_ao <- gto_M(atom = water, basis = "cc-pvtz", verbose = 0)$nao_nr()
c(basis_functions = n_ao, unique_integrals = n_ao^4 / 8)
```

     basis_functions unique_integrals
                  58          1414562 

**Summary of the example.** Slater functions have the right shape, a
cusp at the nucleus and an exponential tail, but their many-centre
integrals are expensive. Gaussians are flat at the nucleus and decay too
fast, but the product of two Gaussians is one Gaussian
([Figure 1.3](#fig-gaussian-product)), which makes the millions of
integrals of a molecule cheap. This trade is why nearly all molecular
codes, PySCF included, use Gaussian basis functions.

## 2 Fitting a Slater function with Gaussians: STO-nG

### 2.1 The least-squares fit

A single Gaussian is a poor Slater function, but a fixed sum of several
Gaussians can be a good one. A **contracted Gaussian** is

``` math
R^\text{CGTO}(r) = \sum_{i=1}^{n} c_i\, N_i\, r^l e^{-\alpha_i r^2},
```

with exponents $`\alpha_i`$ and contraction coefficients $`c_i`$ chosen
once and then frozen. The SCF never changes them, so the calculation
still has one basis function where there are $`n`$ primitives. Hehre,
Stewart and Pople (1969) chose them by **least squares**, minimising

``` math
\varepsilon = \int_0^\infty \left(R^\text{STO}(r) - R^\text{CGTO}(r)\right)^2 r^2\, dr
 = 2 - 2S, \qquad S = \int_0^\infty R^\text{STO} R^\text{CGTO} r^2\, dr .
```

The second form holds for normalised functions: minimising the error
means maximising the overlap $`S`$. For fixed exponents, the best
coefficients follow from linear algebra, $`c \propto A^{-1}b`$, where
$`A`$ is the overlap matrix of the primitives and $`b`$ their overlaps
with the STO.
[`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md)
therefore only optimises the exponents. The fits for $`n`$ = 1, 2, 3 and
6 Gaussians, for a 1s Slater function with $`\zeta = 1`$:

``` r

fits <- lapply(c(1, 2, 3, 6), sto_fit)
names(fits) <- paste0("STO-", c(1, 2, 3, 6), "G")
fits[["STO-3G"]]
```

    <sto_fit> STO-3G fit of the 1s Slater function(s), zeta = 1
      exponent        1s
     2.2276603 0.1543290
     0.4057711 0.5353281
     0.1098175 0.4446345
    least-squares error: 1s 3.305e-04 

``` r

knitr::kable(data.frame(fit = names(fits),
                        error = sapply(fits, function(f) f$error),
                        overlap = sapply(fits, function(f) f$overlap)),
             row.names = FALSE, digits = 8,
             col.names = c("fit", "least-squares error ε", "overlap S with the STO"))
```

| fit    | least-squares error ε | overlap S with the STO |
|:-------|----------------------:|-----------------------:|
| STO-1G |            0.04319122 |              0.9784044 |
| STO-2G |            0.00316059 |              0.9984197 |
| STO-3G |            0.00033053 |              0.9998347 |
| STO-6G |            0.00000124 |              0.9999994 |

Table 2.1: Least-squares STO-nG fits of the 1s Slater function with ζ =
1: the error ε = 2 − 2S and the overlap S with the Slater function.

Each Gaussian added lowers the error by roughly an order of magnitude
([Table 2.1](#tbl-sto-ng-fits)). The STO-3G exponents and coefficients
are those published by Hehre, Stewart and Pople (2.22766, 0.405771,
0.109818). For STO-6G the error surface is very flat near its minimum,
so exponents that differ in the third digit give the same error to five
digits.

### 2.2 The fits against PySCF’s STO-nG basis sets

PySCF’s library holds the published STO-nG sets.
[`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md)
reads a basis set into a data frame, one row per primitive:

``` r

h_sto3g <- basis_table("sto-3g", "H")
knitr::kable(h_sto3g, digits = 7)
```

| element | basis  | func |   l | shell | primitive |  exponent | coefficient |
|:--------|:-------|:-----|----:|------:|----------:|----------:|------------:|
| H       | sto-3g | s1   |   0 |     1 |         1 | 3.4252509 |   0.1543290 |
| H       | sto-3g | s1   |   0 |     1 |         2 | 0.6239137 |   0.5353281 |
| H       | sto-3g | s1   |   0 |     1 |         3 | 0.1688554 |   0.4446345 |

Table 2.2: Hydrogen STO-3G in PySCF’s basis library, one row per
primitive (from basis_table()).

These ([Table 2.2](#tbl-pyscf-sto3g-h)) are not the exponents of the
$`\zeta = 1`$ fit, but every one is larger by the same factor. The fit
to $`e^{-\zeta r}`$ is the fit to $`e^{-r}`$ with all exponents
multiplied by $`\zeta^2`$ (substitute $`r \to \zeta r`$) and the
coefficients unchanged. The STO-nG sets use $`\zeta = 1.24`$ for
hydrogen, a value Hehre, Stewart and Pople optimised for small
molecules, where the electron is held more tightly than in the free
atom:

``` r

ratio <- h_sto3g$exponent / fits[["STO-3G"]]$exponents
c(ratio = ratio, zeta = sqrt(ratio))
```

    ratio1 ratio2 ratio3  zeta1  zeta2  zeta3
    1.5376 1.5376 1.5376 1.2400 1.2400 1.2400 

``` r

all.equal(h_sto3g$coefficient, unname(fits[["STO-3G"]]$coefficients[, 1]), tolerance = 1e-6)
```

    [1] TRUE

### 2.3 How good is the fit?

All four fits, starting with the radial function
([Figure 2.1](#fig-fits-radial)). With three or more Gaussians the fit
lies almost on the Slater curve over most of the range:

``` r

plot_radial_functions(fits)
```

Figure 2.1: The 1s Slater function (ζ = 1) and its STO-1G, STO-2G,
STO-3G and STO-6G fits ([Table 2.1](#tbl-sto-ng-fits)).

The difference from the Slater function shows where the fit fails
([Figure 2.2](#fig-fits-difference)). The error is largest at the
nucleus, where no sum of Gaussians can have a cusp. Each extra Gaussian
makes the region of failure smaller and squeezes it towards $`r = 0`$:

``` r

plot_radial_functions(fits, quantity = "difference")
```

Figure 2.2: Difference between each fit of
[Figure 2.1](#fig-fits-radial) and the Slater function.

Zoomed in on the nucleus: the fits are flat at $`r = 0`$ and fall short
of the Slater peak $`R(0) = 2`$ (STO-1G 0.95, STO-3G 1.61, STO-6G 1.88):

``` r

plot_radial_functions(fits, range = c(0, 0.4))
```

Figure 2.3: [Figure 2.1](#fig-fits-radial) near the nucleus (r \< 0.4
bohr): the fits are flat at r = 0 and miss the cusp.

On a logarithmic scale the tail failure shows. Every fit is fine to 3-5
bohr and then drops away. Far out, the most diffuse primitive decides
the decay, as $`e^{-\alpha_\text{min} r^2}`$:

``` r

plot_radial_functions(fits, range = c(0, 12), log = TRUE)
```

Figure 2.4: [Figure 2.1](#fig-fits-radial) on a logarithmic scale up to
12 bohr: the Gaussian tails fall off too fast.

The contraction itself ([Figure 2.5](#fig-fits-primitives)): the three
weighted primitives of STO-3G (dashed) sum to the contracted function.
The tight primitive ($`\alpha`$ = 2.23) builds the peak near the
nucleus, and the diffuse one ($`\alpha`$ = 0.11) the outer part:

``` r

plot_radial_functions(list(sto_fit(3)), primitives = TRUE)
```

Figure 2.5: The contracted STO-3G function and its three weighted
primitives (dashed), which sum to it.

**Summary of the example.** A fixed sum of Gaussians, a contracted
function, can imitate a Slater function: the least-squares error falls
by about an order of magnitude per added Gaussian
([Table 2.1](#tbl-sto-ng-fits)), and the fit done in R reproduces the
published STO-3G. The remaining error sits at the nucleus, where no sum
of Gaussians has a cusp ([Figure 2.3](#fig-fits-cusp)), and in the far
tail ([Figure 2.4](#fig-fits-tail)).

## 3 The hydrogen atom: what the fit means for the energy

### 3.1 The Slater function is exact

For one electron in the field of a proton,
$`H = -\tfrac12\nabla^2 - 1/r`$. For a 1s Slater function the kinetic
and potential energies are $`\langle T\rangle = \zeta^2/2`$ and
$`\langle V\rangle = -\zeta`$, so

``` math
E(\zeta) = \frac{\zeta^2}{2} - \zeta, \qquad \text{minimal at } \zeta = 1: \quad E = -0.5\ \text{Eh},
```

the exact energy. The molecular value $`\zeta = 1.24`$ of the STO-nG
sets is wrong for the free atom:

``` r

E_sto <- function(zeta) zeta^2 / 2 - zeta
c(E_zeta_1 = E_sto(1), E_zeta_1.24 = E_sto(1.24))
```

       E_zeta_1 E_zeta_1.24
        -0.5000     -0.4712 

The free H atom with STO-6G on the [HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#h2-first)
is −0.471039 Eh, close to this −0.4712 Eh. That error comes from
$`\zeta`$, not from the Gaussian fit.

### 3.2 Gaussian integrals in closed form

For normalised s primitives
$`g_i = (2\alpha_i/\pi)^{3/4} e^{-\alpha_i r^2}`$ on one centre, the
overlap, kinetic and nuclear-attraction integrals are

``` math
S_{ij} = \left(\frac{2\sqrt{\alpha_i\alpha_j}}{\alpha_i + \alpha_j}\right)^{3/2},
\qquad
T_{ij} = \frac{3\alpha_i\alpha_j}{\alpha_i + \alpha_j}\, S_{ij},
\qquad
V_{ij} = -\frac{2\pi N_i N_j}{\alpha_i + \alpha_j},
```

where $`N_i = (2\alpha_i/\pi)^{3/4}`$. This is the convenience of
Gaussians in its simplest form. A wave function
$`\psi = \sum_i c_i g_i`$ can be treated in two ways:

- **contracted**: $`c`$ fixed by the STO-nG fit; one basis function,
  $`E = c^\mathsf{T}(T+V)c\,/\,c^\mathsf{T}Sc`$;
- **uncontracted**: the same primitives as $`n`$ independent basis
  functions; the coefficients are chosen variationally, from the lowest
  eigenvalue of $`(T+V)c = E\,Sc`$.

The variational principle then gives an order: the contracted energy
lies above the uncontracted one. Optimising the exponents for the
energy, not for the shape, gives the lowest energy possible with $`n`$
Gaussians.

``` r

h_matrices <- function(alpha) {
  N  <- (2 * alpha / pi)^(3/4)
  ab <- outer(alpha, alpha, "+")
  S  <- outer(N, N) * (pi / ab)^1.5
  list(S = S, T = 3 * outer(alpha, alpha) / ab * S, V = -outer(N, N) * 2 * pi / ab)
}
E_contracted <- function(alpha, c) {
  m <- h_matrices(alpha)
  drop(t(c) %*% (m$T + m$V) %*% c / (t(c) %*% m$S %*% c))
}
E_uncontracted <- function(alpha) {
  m <- h_matrices(alpha)
  min(Re(eigen(solve(m$S, m$T + m$V), only.values = TRUE)$values))
}

h_energy <- do.call(rbind, lapply(1:6, function(n) {
  f <- sto_fit(n)
  best <- if (n == 1) optimize(function(x) E_uncontracted(exp(x)), c(-5, 3), tol = 1e-12)$objective else
    optim(log(f$exponents), function(x) E_uncontracted(exp(x)), method = "BFGS",
          control = list(reltol = 1e-14))$value
  data.frame(n = n,
             contracted   = E_contracted(f$exponents, f$coefficients[, 1]),
             uncontracted = E_uncontracted(f$exponents),
             optimised    = best)
}))
knitr::kable(h_energy, digits = 6,
             col.names = c("n Gaussians", "STO-nG, contracted (Eh)",
                           "same exponents, uncontracted (Eh)", "energy-optimised exponents (Eh)"))
```

| n Gaussians | STO-nG, contracted (Eh) | same exponents, uncontracted (Eh) | energy-optimised exponents (Eh) |
|---:|---:|---:|---:|
| 1 | -0.424218 | -0.424218 | -0.424413 |
| 2 | -0.481155 | -0.481993 | -0.485813 |
| 3 | -0.494907 | -0.495010 | -0.496979 |
| 4 | -0.498481 | -0.498494 | -0.499278 |
| 5 | -0.499506 | -0.499507 | -0.499795 |
| 6 | -0.499827 | -0.499827 | -0.499925 |

Table 3.1: Energy of the hydrogen atom with n Gaussian s functions: the
STO-nG contraction, the same primitives uncontracted, and exponents
optimised for the energy (exact: −0.5 Eh).

PySCF gives the same energy with the fitted basis: a basis in PySCF’s
format is part of the
[`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md)
result:

``` r

f3 <- sto_fit(3)
str(f3$basis)
```

    List of 1
     $ :List of 4
      ..$ : int 0
      ..$ : num [1:2] 2.228 0.154
      ..$ : num [1:2] 0.406 0.535
      ..$ : num [1:2] 0.11 0.445

``` r

h3 <- gto_M(atom = "H 0 0 0", basis = list(H = f3$basis), spin = 1, verbose = 0)
c(PySCF = scf$UHF(h3)$kernel(), by_hand = h_energy$contracted[3])
```

         PySCF    by_hand
    -0.4949071 -0.4949071 

The errors relative to the exact −0.5 Eh on a logarithmic scale
([Figure 3.1](#fig-h-atom-error)). Each extra Gaussian gains roughly a
factor of 3-4. Even six Gaussians are 0.2 mEh (contracted) or 0.08 mEh
(optimised) above the exact energy, which shows how slowly Gaussians
converge towards a cusp:

``` r

he <- rbind(data.frame(n = h_energy$n, set = "STO-nG, contracted", E = h_energy$contracted),
            data.frame(n = h_energy$n, set = "same exponents, uncontracted", E = h_energy$uncontracted),
            data.frame(n = h_energy$n, set = "energy-optimised exponents", E = h_energy$optimised))
he$error <- (he$E + 0.5) * 1000
he$text <- sprintf("%s<br>n = %d<br>E = %.6f Eh<br>error = %.3f mEh", he$set, he$n, he$E, he$error)
p <- ggplot(he, aes(n, error, colour = set, group = set, text = text)) +
  geom_line() + geom_point(size = 2) +
  scale_y_log10() + scale_x_continuous(breaks = 1:6) +
  scale_colour_manual(values = c("#d95f02", "#7570b3", "#1b9e77")) +
  labs(x = "number of Gaussian primitives", y = "E - E(exact) (mEh)", colour = NULL) +
  theme_minimal()
ggplotly(p, tooltip = "text")
```

Figure 3.1: Energy error of the hydrogen atom against the number of
Gaussian primitives for the three treatments of
[Table 3.1](#tbl-h-atom-energies) (log scale).

### 3.3 The local energy: where the energy error comes from

For an exact eigenfunction, the **local energy**
$`E_L(r) = (H\psi)(r)/\psi(r)`$ is the same constant everywhere. For the
Slater function with $`\zeta = 1`$ it is −0.5 Eh at every $`r`$. For an
approximate $`\psi`$ it varies, and where it varies shows where $`\psi`$
is wrong. For a sum of s Gaussians,
$`\nabla^2 e^{-\alpha r^2} = (4\alpha^2r^2 - 6\alpha)\,e^{-\alpha r^2}`$,
so

``` math
E_L(r) = -\frac{\sum_i c_i N_i (2\alpha_i^2 r^2 - 3\alpha_i)\, e^{-\alpha_i r^2}}
               {\sum_i c_i N_i\, e^{-\alpha_i r^2}} - \frac1r .
```

At the nucleus the kinetic term stays finite (a Gaussian has no cusp),
while $`-1/r`$ goes to $`-\infty`$. In the exact function the cusp makes
the kinetic term cancel $`-1/r`$ exactly; this is Kato’s cusp condition
again. Far out, the Gaussian decays too fast and $`E_L`$ drops again:

``` r

local_energy <- function(f, r) {
  w <- f$coefficients[, 1] * (2 * f$exponents / pi)^(3/4)
  g <- outer(r, f$exponents, function(r, a) exp(-a * r^2))
  num <- (g * outer(r^2, 2 * f$exponents^2) - g * outer(rep(1, length(r)), 3 * f$exponents)) %*% w
  -drop(num / (g %*% w)) - 1 / r
}
r <- seq(0.01, 6, length.out = 600)
el <- rbind(data.frame(fit = "Slater, zeta = 1", r = r, E_L = -0.5),
            do.call(rbind, lapply(names(fits), function(k)
              data.frame(fit = k, r = r, E_L = local_energy(fits[[k]], r)))))
el$fit <- factor(el$fit, levels = c("Slater, zeta = 1", names(fits)))
el$text <- sprintf("%s<br>r = %.3f bohr<br>E_L = %.4f Eh", el$fit, el$r, el$E_L)
p <- ggplot(el, aes(r, E_L, colour = fit, group = fit, text = text)) +
  geom_line(linewidth = 0.8) +
  coord_cartesian(ylim = c(-3, 1)) +
  scale_colour_manual(values = c("black", "#d95f02", "#1b9e77", "#7570b3", "#e7298a")) +
  labs(x = "r (bohr)", y = "local energy E_L(r) (Eh)", colour = NULL) +
  theme_minimal()
ggplotly(p, tooltip = "text")
```

Figure 3.2: Local energy E_L(r) = Hψ/ψ of the hydrogen atom for the
Slater function (constant −0.5 Eh) and the STO-nG fits of
[Table 2.1](#tbl-sto-ng-fits).

In between, $`E_L`$ oscillates around −0.5 Eh (STO-3G: between about
−0.42 and −0.70 Eh from 0.3 to 6 bohr). More Gaussians shrink the
oscillation and push the failure closer to the nucleus and further out:
STO-6G stays within 0.01 Eh of −0.5 Eh from 1 to 6 bohr, yet is still
about −8 Eh at 0.05 bohr. Near the nucleus, though, the failure never
disappears.

For a molecule, much of the cusp error is the same in the molecule as in
the separate atoms, so it cancels in energy differences. On the [HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#h2-first),
STO-3G and STO-6G give H₂ binding energies within 0.3 mEh of each other,
while the total energies differ by about 9 mEh. A better fit of the
*same* function changes the total energy, not the chemistry. For better
chemistry the basis needs more *functions*, the subject of Part 2.

**Summary of the example.** For the hydrogen atom, better fits approach
the exact −0.5 Eh slowly: six Gaussians are still 0.2 mEh above it
([Table 3.1](#tbl-h-atom-energies)), and the local energy of every
Gaussian function diverges at the nucleus
([Figure 3.2](#fig-local-energy)). Much of this cusp error cancels in
energy differences. Better chemistry therefore needs more functions, not
better fits of one function.

## 4 2s and 2p functions: shared exponents

### 4.1 The STO-3G “sp shell”

For an atom of the second row, a minimal basis has 1s, 2s and 2p
functions. Slater’s 2s and 2p have the same radial form,
$`R = N r e^{-\zeta r}`$. Note that the Slater 2s has **no radial
node**. Hehre, Stewart and Pople fitted 2s with s-type Gaussians
($`r^0`$) and 2p with p-type Gaussians ($`r^1`$). Both fits share **one
set of exponents**, and the sum of the two least-squares errors is
minimised. Shared exponents make the integrals cheaper: an “sp shell”
has one exponent set for four functions.
[`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md)
does the same with `l = c(0, 1)`:

``` r

sp <- sto_fit(3, n = 2, l = c(0, 1))
sp
```

    <sto_fit> STO-3G fit of the 2s/2p Slater function(s), zeta = 1
       exponent          2s        2p
     0.99420334 -0.09996722 0.1559162
     0.23103141  0.39951258 0.6076837
     0.07513858  0.70011569 0.3919576
    least-squares error: 2s 6.423e-04, 2p 3.604e-04 

PySCF’s STO-3G for oxygen has the same coefficients
([Table 4.1](#tbl-o-sto3g)). Again the exponents are scaled, here by
$`\zeta_{2sp}^2`$ for the 2sp shell and by $`\zeta_{1s}^2`$ for 1s
([Table 4.2](#tbl-sto3g-zeta)):

``` r

o_sto3g <- basis_table("sto-3g", "O")
knitr::kable(o_sto3g, digits = 7)
```

| element | basis  | func |   l | shell | primitive |   exponent | coefficient |
|:--------|:-------|:-----|----:|------:|----------:|-----------:|------------:|
| O       | sto-3g | s1   |   0 |     1 |         1 | 130.709320 |   0.1543290 |
| O       | sto-3g | s1   |   0 |     1 |         2 |  23.808861 |   0.5353281 |
| O       | sto-3g | s1   |   0 |     1 |         3 |   6.443608 |   0.4446345 |
| O       | sto-3g | s2   |   0 |     2 |         1 |   5.033151 |  -0.0999672 |
| O       | sto-3g | s2   |   0 |     2 |         2 |   1.169596 |   0.3995128 |
| O       | sto-3g | s2   |   0 |     2 |         3 |   0.380389 |   0.7001155 |
| O       | sto-3g | p1   |   1 |     3 |         1 |   5.033151 |   0.1559163 |
| O       | sto-3g | p1   |   1 |     3 |         2 |   1.169596 |   0.6076837 |
| O       | sto-3g | p1   |   1 |     3 |         3 |   0.380389 |   0.3919574 |

Table 4.1: Oxygen STO-3G in PySCF’s basis library: the 1s function (s1)
and the 2sp shell (s2, p1), whose s and p functions share their
exponents.

``` r

knitr::kable(data.frame(func = c("s1 (1s)", "s2 (2s)", "p1 (2p)"),
           zeta = c(sqrt(o_sto3g$exponent[o_sto3g$func == "s1"][1] / fits[["STO-3G"]]$exponents[1]),
                    sqrt(o_sto3g$exponent[o_sto3g$func == "s2"][1] / sp$exponents[1]),
                    sqrt(o_sto3g$exponent[o_sto3g$func == "p1"][1] / sp$exponents[1]))),
             digits = 4, col.names = c("function", "zeta (bohr^-1)"))
```

| function | zeta (bohr^-1) |
|:---------|---------------:|
| s1 (1s)  |           7.66 |
| s2 (2s)  |           2.25 |
| p1 (2p)  |           2.25 |

Table 4.2: Slater exponents ζ of the oxygen STO-3G functions, from the
ratio of PySCF’s exponents ([Table 4.1](#tbl-o-sto3g)) to those of the ζ
= 1 fits.

The fitted 2s and 2p next to the Slater function
([Figure 4.1](#fig-sp-fit); one curve: 2s and 2p have the same Slater
radial part). The 2p fit is good because the $`r^1`$ of a p Gaussian
copies the $`r^1`$ of the Slater function and vanishes at the nucleus.
An s Gaussian cannot vanish at $`r = 0`$. The fitted 2s gets close with
a *negative* coefficient on its tightest primitive, which digs a dip at
the nucleus:

``` r

plot_radial_functions(sp)
```

Figure 4.1: The 2s/2p Slater function (ζ = 1; one curve, since 2s and 2p
have the same radial part) and its STO-3G fits with shared exponents.

``` r

plot_radial_functions(list("STO 2s" = sp$sto[["2s"]], "STO-3G 2s" = sp$gto[["2s"]]),
                      primitives = TRUE)
```

Figure 4.2: The STO-3G 2s fit and its weighted primitives (dashed): the
negative coefficient of the tightest primitive makes the dip at the
nucleus.

### 4.2 Where the 2s node comes from

The 2s *orbital* of the oxygen atom has a radial node, though no basis
function has one. The node is made by the SCF: the 2s orbital must be
orthogonal to 1s, and the two basis functions are not orthogonal
($`S_{1s,2s} = 0.237`$). The SCF therefore mixes in some 1s with a
negative sign. In ROHF/STO-3G for the oxygen atom (triplet ground
state), the second orbital is
$`\phi_{2s} = C_{1}\chi_{1s} + C_{2}\chi_{2s}`$:

``` r

o_atom <- gto_M(atom = "O 0 0 0", basis = "sto-3g", spin = 2, verbose = 0)
o_mf <- scf$ROHF(o_atom)
o_mf$kernel()
```

    [1] -73.80415

``` r

C <- o_mf$mo_coeff
round(C[1:2, 1:2], 4)                         # rows: 1s, 2s basis functions; columns: orbitals 1 and 2
```

           [,1]    [,2]
    [1,] 0.9950 -0.2632
    [2,] 0.0202  1.0291

``` r

o_atom$intor("int1e_ovlp")[1, 2]               # overlap of the two s basis functions
```

    [1] 0.2367039

[`gto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
can take any combination of primitives, so the two orbitals can be built
as radial functions and plotted next to the basis functions they are
made of. The ROHF 2s orbital crosses zero; the basis functions do not:

``` r

chi <- list(s1 = gto_function(o_sto3g, func = "s1"), s2 = gto_function(o_sto3g, func = "s2"))
# an orbital C1 chi_1s + C2 chi_2s as one contracted function of all six primitives
orbital <- function(k, name) {
  w <- c(C[1, k] * chi$s1$norm * chi$s1$coefficient, C[2, k] * chi$s2$norm * chi$s2$coefficient)
  gto_function(c(chi$s1$exponent, chi$s2$exponent), w, name = name)
}
o_funcs <- list("basis function 1s" = chi$s1, "basis function 2s" = chi$s2,
                "ROHF orbital 1s" = orbital(1, "1s"), "ROHF orbital 2s" = orbital(2, "2s"))
plot_radial_functions(o_funcs, range = c(0, 4),
                      colors = c("grey60", "grey30", "#2166ac", "#d95f02"))
```

Figure 4.3: Radial parts of the two s basis functions of oxygen (STO-3G,
grey) and of the ROHF 1s and 2s orbitals built from them. Only the 2s
orbital has a node.

``` r

node <- uniroot(function(r) radial_values(o_funcs[["ROHF orbital 2s"]], r), c(0.05, 1))$root
c(node_bohr = node, node_angstrom = node * 0.529177)
```

        node_bohr node_angstrom
        0.2784096     0.1473280 

The node falls at 0.28 bohr (0.15 Å), inside the 1s region. With Slater
functions the picture is the same: Slater-type basis functions are
nodeless, and the nodes of the atomic orbitals come from orthogonality.

The minimal basis has exactly one function per occupied atomic orbital,
and its shape is frozen. Part 2 frees it: split-valence sets give the
valence shell two or more functions of different size, polarisation
functions add higher angular momentum, and diffuse functions repair the
tail.

**Summary of the example.** In STO-3G the 2s and 2p functions share
their exponents (an sp shell, [Table 4.1](#tbl-o-sto3g)), which keeps
the integrals cheap, and the s fit needs a negative coefficient to
imitate the nodeless Slater 2s ([Figure 4.2](#fig-sp-primitives)). The
radial nodes of atomic orbitals are not in the basis functions: the SCF
creates them by making 2s orthogonal to 1s
([Figure 4.3](#fig-o-orbitals)).

## 5 The anatomy of a Gaussian basis set

### 5.1 From minimal to split valence, polarisation and diffuse functions

Gaussian basis sets are built up in steps. Each step adds a kind of
freedom that the previous level lacks.

- **Minimal** (STO-3G): one function per occupied atomic orbital, with a
  frozen size and shape. Oxygen gets 1s, 2s and 2p; hydrogen gets 1s.
- **Split valence** (3-21G, 6-31G; “double-zeta”, DZ): the core keeps
  one function, but each valence orbital gets two, an inner (tight) and
  an outer (diffuse) one. The SCF decides how they mix, so a valence
  orbital can *shrink or swell* to suit its surroundings. Triple-zeta
  (TZ) sets give three valence functions, quadruple-zeta (QZ) sets four.
- **Polarisation functions** (the `*` of 6-31G\*, the “P” of def2-SVP,
  the “p” of cc-pVDZ): functions of higher angular momentum than any
  occupied orbital, such as d on oxygen and p on hydrogen. Mixed into
  the valence orbitals, they let them bend and shift off the nucleus, as
  bonds require.
- **Diffuse functions** (the `+` of 6-31+G\*, the “aug-” of aug-cc-pVDZ,
  the “D” of def2-SVPD): very small exponents for the far tail that the
  STO-nG fits miss (section [2](#sec-sto-ng)). Anions, dipole moments,
  polarisabilities, weak interactions and excited states need them.

[`basis_summary()`](https://akihav-utu.github.io/Ouroboros/reference/basis_summary.md)
lists the composition of each basis in the usual notation
([Table 5.1](#tbl-basis-summary)): the primitives in parentheses, the
contracted functions in brackets, and the number of basis functions (5
per d shell, 7 per f shell):

``` r

families <- c("sto-3g", "3-21g", "6-31g", "6-31g*", "6-31g**", "6-31+g*", "6-311g**",
              "def2-svp", "def2-tzvp", "cc-pvdz", "cc-pvtz", "aug-cc-pvdz")
comp <- basis_summary(families, c("O", "H"))
comp_o <- comp[comp$element == "O", ]
comp_h <- comp[comp$element == "H", ]
knitr::kable(data.frame(basis = comp_o$basis, comp_o$primitives, comp_o$contracted,
                        comp_o$n_functions, comp_h$contracted, comp_h$n_functions,
                        water = comp_o$n_functions + 2 * comp_h$n_functions),
             col.names = c("basis", "O primitives", "O contracted", "O functions",
                           "H contracted", "H functions", "water functions"))
```

| basis | O primitives | O contracted | O functions | H contracted | H functions | water functions |
|:---|:---|:---|---:|:---|---:|---:|
| sto-3g | (6s3p) | \[2s1p\] | 5 | \[1s\] | 1 | 7 |
| 3-21g | (6s3p) | \[3s2p\] | 9 | \[2s\] | 2 | 13 |
| 6-31g | (10s4p) | \[3s2p\] | 9 | \[2s\] | 2 | 13 |
| 6-31g\* | (10s4p1d) | \[3s2p1d\] | 14 | \[2s\] | 2 | 18 |
| 6-31g\*\* | (10s4p1d) | \[3s2p1d\] | 14 | \[2s1p\] | 5 | 24 |
| 6-31+g\* | (11s5p1d) | \[4s3p1d\] | 18 | \[2s\] | 2 | 22 |
| 6-311g\*\* | (11s5p1d) | \[4s3p1d\] | 18 | \[3s1p\] | 6 | 30 |
| def2-svp | (7s4p1d) | \[3s2p1d\] | 14 | \[2s1p\] | 5 | 24 |
| def2-tzvp | (11s6p2d1f) | \[5s3p2d1f\] | 31 | \[3s1p\] | 6 | 43 |
| cc-pvdz | (9s4p1d) | \[3s2p1d\] | 14 | \[2s1p\] | 5 | 24 |
| cc-pvtz | (10s5p2d1f) | \[4s3p2d1f\] | 30 | \[3s2p1d\] | 14 | 58 |
| aug-cc-pvdz | (10s5p2d) | \[4s3p2d\] | 23 | \[3s2p\] | 9 | 41 |

Table 5.1: Composition of twelve basis sets for oxygen and hydrogen:
primitives (parentheses), contracted functions (brackets) and the number
of basis functions.

### 5.2 The basis set as a picture

[`plot_basis_exponents()`](https://akihav-utu.github.io/Ouroboros/reference/plot_basis_exponents.md)
draws each contracted function as a row. Each primitive is a dot at its
exponent, the dot size gives the weight $`|c_i|`$ of the primitive, and
a line spans the primitives of the function. Tight functions, near the
nucleus, are on the right; diffuse ones on the left. Oxygen in six basis
sets:

``` r

plot_basis_exponents(c("sto-3g", "6-31g", "6-31g*", "6-31+g*", "cc-pvdz", "aug-cc-pvdz"),
                     "O", ncol = 2)
```

Figure 5.1: Exponents of the oxygen basis functions in six basis sets.
Each row is one contracted function, each dot a primitive at its
exponent; the dot size is the weight \|c\| of the primitive, the colour
the angular momentum.

[Figure 5.1](#fig-basis-exponents) shows how the sets are built.

- **STO-3G**: three functions of three primitives each. The 2s (s2) and
  2p (p1) rows share their exponents (the sp shell of section
  [4](#sec-sp-shells)).
- **6-31G**: the core function s1 is one contraction of **6**
  primitives. The valence is split into an inner contraction of **3**
  (s2 and p1, again an sp shell) and a single outer primitive, **1** (s3
  and p2). Hence the name 6-31G.
- **6-31G\***: one d function (d1) is added. Its exponent (0.8) is in
  the valence range: it does not describe d electrons, which oxygen does
  not have, but polarises the 2p shell.
- **6-31+G\***: one more diffuse s and p (s4 and p3, exponent 0.085) on
  the far left.
- **cc-pVDZ**: a *general contraction*. s1 and s2 use the same
  primitives with different coefficients; this is how Dunning’s sets
  describe 1s and 2s from one set of exponents.
- **aug-cc-pVDZ**: cc-pVDZ plus one diffuse function of each angular
  momentum (s, p and d).

### 5.3 Four families of basis sets

Most Gaussian basis sets in use today come from four groups. They follow
the same ladder of zeta levels, but they were built for different
purposes, and this shows in how they are constructed.

- **Pople** (John Pople and co-workers, 1969-1984): STO-3G, 3-21G, 6-31G
  and 6-311G, with the polarisation (`*`, `(d,p)`) and diffuse (`+`)
  extensions. They were made for Hartree-Fock calculations on organic
  molecules, when computers were small. The s and p functions of a
  valence shell share their exponents (sp shells, as in STO-3G, section
  [4](#sec-sp-shells)), which makes the integrals cheaper. Each
  primitive belongs to one contracted function (a *segmented*
  contraction). They are compact and still common for geometries
  (6-31G\*), but they were not designed for correlated methods.
- **Dunning** (Thom Dunning, 1989; the diffuse aug- sets with Kendall
  and Harrison, 1992): the correlation-consistent cc-pVXZ sets, X = D,
  T, Q, 5. They were made for correlated methods: the polarisation
  functions are added in groups that recover similar amounts of
  correlation energy. The energy therefore converges systematically with
  X and can be extrapolated, as on the [HF
  page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#basis-sets)
  and the [post-HF
  page](https://akihav-utu.github.io/Ouroboros/articles/post_hartree_fock.md).
  They use a *general* contraction: the core and valence s functions are
  built from the same primitives with different coefficients (cc-pVDZ in
  [Figure 5.1](#fig-basis-exponents)). The polarisation sets are large;
  cc-pVTZ already has f functions on oxygen and d on hydrogen.
- **Karlsruhe** (Reinhart Ahlrichs’ group; the def2 sets of Weigend and
  Ahlrichs, 2005): def2-SVP, def2-TZVP and def2-QZVP, with variants that
  add polarisation (def2-TZVPP) or diffuse functions (def2-SVPD). They
  were made for consistent quality across the periodic table, from H to
  Rn, with effective core potentials from Rb on (section
  [8](#sec-recommendations)). They are segmented and economical, and are
  a common default for DFT.
- **Jensen** (Frank Jensen: the polarisation-consistent pc-n sets, 2001,
  and their segmented form pcseg-n, 2014): n = 0 to 4, where pcseg-1 is
  double-zeta. They were made for DFT: they converge towards the DFT
  basis-set limit as systematically as the cc-pVXZ sets converge the
  correlation energy. There are variants for properties, such as
  pcSseg-n for NMR shieldings.

[Table 5.2](#tbl-families) compares the four families at each zeta
level, using the same
[`basis_summary()`](https://akihav-utu.github.io/Ouroboros/reference/basis_summary.md)
as above, together with how each set shares its exponents:

``` r

family_sets <- data.frame(
  family = c("Pople", "Pople", "Dunning", "Dunning", "Dunning", "Karlsruhe", "Karlsruhe",
             "Karlsruhe", "Jensen", "Jensen", "Jensen"),
  zeta = c("DZ", "TZ", "DZ", "TZ", "QZ", "DZ", "TZ", "QZ", "DZ", "TZ", "QZ"),
  basis = c("6-31g*", "6-311g**", "cc-pvdz", "cc-pvtz", "cc-pvqz", "def2-svp", "def2-tzvp",
            "def2-qzvp", "pcseg-1", "pcseg-2", "pcseg-3"))
sharing <- function(b) {
  tb <- basis_table(b, "O")
  e <- signif(tb$exponent, 10)
  general <- any(sapply(split(e, tb$l), function(x) any(duplicated(x))))
  sp <- length(intersect(e[tb$l == 0], e[tb$l == 1])) > 0
  paste(c(if (sp) "sp shells", if (general) "general contraction"), collapse = ", ") |>
    (\(x) if (x == "") "segmented" else x)()
}
fam_tab <- do.call(rbind, lapply(seq_len(nrow(family_sets)), function(i) {
  s <- basis_summary(family_sets$basis[i], c("O", "H"))
  data.frame(family_sets[i, ], O = s$contracted[1], H = s$contracted[2],
             water = s$n_functions[1] + 2 * s$n_functions[2],
             sharing = sharing(family_sets$basis[i]))
}))
knitr::kable(fam_tab, row.names = FALSE,
             col.names = c("family", "zeta", "basis", "O contracted", "H contracted",
                           "water functions", "exponents"))
```

| family | zeta | basis | O contracted | H contracted | water functions | exponents |
|:---|:---|:---|:---|:---|---:|:---|
| Pople | DZ | 6-31g\* | \[3s2p1d\] | \[2s\] | 18 | sp shells |
| Pople | TZ | 6-311g\*\* | \[4s3p1d\] | \[3s1p\] | 30 | sp shells |
| Dunning | DZ | cc-pvdz | \[3s2p1d\] | \[2s1p\] | 24 | general contraction |
| Dunning | TZ | cc-pvtz | \[4s3p2d1f\] | \[3s2p1d\] | 58 | general contraction |
| Dunning | QZ | cc-pvqz | \[5s4p3d2f1g\] | \[4s3p2d1f\] | 115 | general contraction |
| Karlsruhe | DZ | def2-svp | \[3s2p1d\] | \[2s1p\] | 24 | segmented |
| Karlsruhe | TZ | def2-tzvp | \[5s3p2d1f\] | \[3s1p\] | 43 | segmented |
| Karlsruhe | QZ | def2-qzvp | \[7s4p3d2f1g\] | \[4s3p2d1f\] | 117 | segmented |
| Jensen | DZ | pcseg-1 | \[3s2p1d\] | \[2s1p\] | 24 | segmented |
| Jensen | TZ | pcseg-2 | \[4s3p2d1f\] | \[3s2p1d\] | 58 | segmented |
| Jensen | QZ | pcseg-3 | \[5s4p4d2f1g\] | \[4s4p2d1f\] | 126 | segmented |

Table 5.2: The four basis-set families at each zeta level: composition
for oxygen and hydrogen, the number of basis functions for water, and
how the exponents are shared (an sp shell: s and p functions with common
exponents; a general contraction: functions of one angular momentum
built from the same primitives).

At the same zeta level the sets differ in size. For water, def2-TZVP has
43 functions against 58 for cc-pVTZ and pcseg-2, because it gives
hydrogen only one p set and no d. Section [7](#sec-cost) shows what this
means for the energy. The construction can be seen when the triple-zeta
sets of the four families are drawn side by side
([Figure 5.2](#fig-families-tz)). The s1 and s2 rows of cc-pVTZ share
their primitives (the general contraction), while the other three sets
give each function its own primitives:

``` r

plot_basis_exponents(c("6-311g**", "cc-pvtz", "def2-tzvp", "pcseg-2"), "O", ncol = 2)
```

Figure 5.2: Exponents of the oxygen basis functions in the triple-zeta
sets of the four families (drawn as in
[Figure 5.1](#fig-basis-exponents)).

### 5.4 Reading the names

[Table 5.3](#tbl-basis-names) decodes the names.

| name | read as |
|----|----|
| STO-3G | minimal; each function a 3-Gaussian fit of a Slater function |
| 3-21G, 6-31G | split valence (DZ): core of 3 or 6 primitives; valence split into 2+1 or 3+1 |
| 6-311G | triple-split valence (TZ): 3+1+1 |
| 6-31G\* = 6-31G(d) | plus d on the heavy atoms (C, N, O, …) |
| 6-31G\*\* = 6-31G(d,p) | plus d on the heavy atoms and p on H |
| 6-31+G\*, 6-31++G\*\* | `+`: diffuse s and p on the heavy atoms; `++`: also diffuse s on H |
| 6-311++G(2d,2p) | TZ, diffuse, two d sets on the heavy atoms and two p sets on H |
| cc-pVXZ (X = D, T, Q, 5) | Dunning’s correlation-consistent polarised valence X-zeta sets, built so that the correlation energy converges smoothly with X |
| aug-cc-pVXZ | cc-pVXZ plus one diffuse function per angular momentum |
| cc-pCVXZ | cc-pVXZ plus tight functions for core correlation |
| def2-SVP, def2-TZVP, def2-QZVP | Karlsruhe (Weigend and Ahlrichs) split-valence, triple- and quadruple-zeta sets with polarisation, for H to Rn, with effective core potentials from Rb on |
| def2-SVPD, def2-TZVPD | the Karlsruhe sets with moderately diffuse functions, for properties |
| pcseg-n (n = 0-4) | Jensen’s polarisation-consistent sets, optimised for DFT; n = 1 is DZ, 2 TZ, 3 QZ |

Table 5.3: How to read basis-set names.

### 5.5 Split valence in action

In a split-valence basis, each valence orbital mixes the inner and the
outer function, and the SCF picks the ratio. The out-of-plane O 2p lone
pair of water, of the hydroxide anion and of the hydronium cation in
6-31G shows this ([Table 5.4](#tbl-split-valence)). The extra electron
of OH⁻ makes the orbital swell (more of the outer function); the
positive charge of H₃O⁺ makes it shrink:

``` r

lone_pair <- function(atom, charge) {
  m <- gto_M(atom = atom, basis = "6-31g", charge = charge, verbose = 0)
  mf <- scf_RHF(m)
  mf$kernel()
  labels <- trimws(unlist(m$ao_labels()))
  occupied <- which(mf$mo_occ > 0)
  inner <- which(labels == "0 O 2px")
  outer <- which(labels == "0 O 3px")
  k <- occupied[which.max(abs(mf$mo_coeff[inner, occupied]))]  # the px lone pair
  data.frame(inner_2px = mf$mo_coeff[inner, k], outer_3px = mf$mo_coeff[outer, k],
             ratio = mf$mo_coeff[outer, k] / mf$mo_coeff[inner, k], energy = mf$mo_energy[k])
}
hydronium <- "O 0 0 0.1; H 0 0.94 -0.27; H -0.81 -0.47 -0.27; H 0.81 -0.47 -0.27"
sv <- rbind(cbind(species = "H3O+", lone_pair(hydronium, 1L)),
            cbind(species = "H2O",  lone_pair(water, 0L)),
            cbind(species = "OH-",  lone_pair("O 0 0 0; H 0 0 0.97", -1L)))
knitr::kable(sv, digits = 4, col.names = c("species", "C(inner O 2px)", "C(outer O 3px)",
                                           "outer / inner", "orbital energy (Eh)"))
```

| species | C(inner O 2px) | C(outer O 3px) | outer / inner | orbital energy (Eh) |
|:--------|---------------:|---------------:|--------------:|--------------------:|
| H3O+    |         0.5508 |         0.3308 |        0.6005 |             -1.1122 |
| H2O     |         0.6418 |         0.5098 |        0.7943 |             -0.5014 |
| OH-     |         0.4935 |         0.4571 |        0.9262 |             -0.0395 |

Table 5.4: The out-of-plane O 2p lone pair of H₃O⁺, H₂O and OH⁻ in
6-31G: coefficients of the inner and outer O 2px functions and their
ratio, and the orbital energy.

PySCF labels the outer function of a split shell with the next principal
number (`3px`). This is a label, not a 3p orbital.

**Summary of the example.** Gaussian basis sets add freedom in steps:
split valence lets orbitals change size
([Table 5.4](#tbl-split-valence)), polarisation lets them change shape,
and diffuse functions describe the tail. The four families differ in
purpose and construction ([Table 5.2](#tbl-families)): Pople’s sets are
compact, with sp shells; Dunning’s are generally contracted and built
for correlated energies; the Karlsruhe def2 sets cover the periodic
table economically; and Jensen’s pcseg sets are tuned for DFT.

## 6 Basis functions and orbitals in 3D

### 6.1 A transition metal: d basis functions and a real d orbital

A basis function is neither occupied nor virtual. It is a building
block, and the SCF decides how much of it goes into each orbital.
Whether a d function becomes part of a *real* orbital depends on the
atom. On oxygen (6-31G\*, section [5](#sec-anatomy)) a d function is
only polarisation: the occupied orbitals of water hold just 0.03
electrons in it. On a transition metal, the 3d functions are a genuine
valence shell.

Chromium hexacarbonyl, Cr(CO)₆, is a closed-shell octahedral complex.
Cr(0) has six d electrons, and the octahedral ligand field splits the d
shell into the occupied t₂g set (d_(xy), d_(xz), d_(yz), pointing
between the ligands) and the empty e_(g) set (d_(z²), d_(x²−y²),
pointing at them). The geometry is close to the experimental one (Cr-C
1.918 Å, C-O 1.141 Å), and the basis is def2-SVP. For Cr this basis has
a split 3d shell and one f function; the f function is the metal’s
polarisation function ([Table 6.1](#tbl-crco6-basis)):

``` r

knitr::kable(basis_summary("def2-svp", c("Cr", "C", "O")), row.names = FALSE,
             col.names = c("basis", "element", "primitives", "contracted",
                           "primitive functions", "basis functions"))
```

| basis    | element | primitives  | contracted   | primitive functions | basis functions |
|:---------|:--------|:------------|:-------------|--------------------:|----------------:|
| def2-svp | Cr      | (14s9p5d1f) | \[5s3p2d1f\] |                  73 |              31 |
| def2-svp | C       | (7s4p1d)    | \[3s2p1d\]   |                  24 |              14 |
| def2-svp | O       | (7s4p1d)    | \[3s2p1d\]   |                  24 |              14 |

Table 6.1: Composition of def2-SVP for the atoms of Cr(CO)₆.

``` r

r_CrC <- 1.918; r_CO <- 1.141
axes <- rbind(c(1, 0, 0), c(-1, 0, 0), c(0, 1, 0), c(0, -1, 0), c(0, 0, 1), c(0, 0, -1))
xyz <- rbind(c(0, 0, 0), r_CrC * axes, (r_CrC + r_CO) * axes)
elements <- c("Cr", rep("C", 6), rep("O", 6))
crco6 <- gto_M(atom = paste(sprintf("%s %.4f %.4f %.4f", elements, xyz[, 1], xyz[, 2], xyz[, 3]),
                            collapse = "; "),
               basis = "def2-svp", verbose = 0)
cr_mf <- scf_RHF(crco6)$density_fit()     # density fitting: about 1 s
invisible(cr_mf$kernel())
cat(sprintf("%d basis functions, E = %.6f Eh, converged: %s\n",
            crco6$nao_nr(), cr_mf$e_tot, cr_mf$converged))
```

    199 basis functions, E = -1718.949733 Eh, converged: TRUE

The three highest occupied orbitals are degenerate (the t₂g set), so any
mixture of them is as good as another. To draw a clean d_(xy)-like
member, the code takes the combination of the three that overlaps most
with the Cr 3d_(xy) basis function.

Finding the empty e_(g)\* pair needs one more idea. Several virtual sets
are rich in Cr d, but most of them only exist because the d shell is
split: they are combinations of the inner and outer d functions, and
have no counterpart in a minimal, chemical description. These are
“basis-set virtuals”. The **valence weight** separates them: the share
of an orbital that lies in the span of a minimal basis of free-atom
orbitals (PySCF’s MINAO). The e_(g)\* pair is the d-rich set with the
largest valence weight; it is rotated onto 3d_(z²). Mulliken populations
show where each orbital lives ([Table 6.2](#tbl-crco6-virtuals),
[Table 6.3](#tbl-crco6-orbitals)):

``` r

labels <- trimws(unlist(crco6$ao_labels()))
atom_of <- elements[as.integer(sub(" .*", "", labels)) + 1]
S <- crco6$intor("int1e_ovlp")
C <- cr_mf$mo_coeff
e <- cr_mf$mo_energy
homo <- sum(cr_mf$mo_occ > 0)
cr_d <- grepl("^0 Cr .*d", labels)
# a degenerate set: indices of the orbitals with (nearly) the energy of orbital k
degenerate <- function(k) which(abs(e - e[k]) < 1e-6)
# the member of a degenerate set closest to one basis function
member <- function(set, ao) {
  v <- C[, set] %*% (t(C[, set]) %*% S[, which(labels == ao)])
  v / sqrt(drop(t(v) %*% S %*% v))
}
population <- function(v, sel) sum(v[sel] * (S[sel, ] %*% v))
t2g <- degenerate(homo)
# valence weight: projection onto the span of the minimal MINAO basis
minao <- gto_M(atom = crco6$atom, basis = "minao", verbose = 0)
S_cross <- pyscf_import("gto")$intor_cross("int1e_ovlp", crco6, minao)
P_valence <- S_cross %*% solve(minao$intor("int1e_ovlp"), t(S_cross))
valence <- function(v) drop(t(v) %*% P_valence %*% v)
```

``` r

# virtual sets with at least 30 % Cr d: which are valence orbitals?
virt <- (homo + 1):ncol(C)
d_rich <- virt[sapply(virt, function(k) population(C[, k], cr_d)) > 0.3]
d_rich <- d_rich[!duplicated(round(e[d_rich], 6))]          # one per degenerate set
knitr::kable(data.frame(energy = e[d_rich], degeneracy = sapply(d_rich, function(k) length(degenerate(k))),
                        Cr_d = sapply(d_rich, function(k) population(C[, k], cr_d)),
                        valence_weight = sapply(d_rich, function(k) valence(C[, k]))),
             digits = 3, col.names = c("virtual set energy (Eh)", "degeneracy", "Cr d", "valence weight"))
```

| virtual set energy (Eh) | degeneracy |  Cr d | valence weight |
|------------------------:|-----------:|------:|---------------:|
|                   0.284 |          2 | 0.521 |          0.803 |
|                   0.974 |          3 | 0.833 |          0.022 |
|                   1.832 |          2 | 0.941 |          0.045 |

Table 6.2: Virtual orbital sets of Cr(CO)₆ with at least 30 % Cr d
character: energy, degeneracy, Mulliken Cr d share and valence weight
(share in the span of the minimal MINAO basis).

``` r

eg <- degenerate(d_rich[which.max(sapply(d_rich, function(k) valence(C[, k])))])
phi_t2g <- member(t2g, "0 Cr 3dxy")
phi_eg  <- member(eg, "0 Cr 3dz^2")
knitr::kable(data.frame(
  orbital = c("t2g (HOMO, occupied)", "eg* (virtual)"),
  degeneracy = c(length(t2g), length(eg)),
  energy = c(e[t2g[1]], e[eg[1]]),
  Cr_d = c(population(phi_t2g, cr_d), population(phi_eg, cr_d)),
  C = c(population(phi_t2g, atom_of == "C"), population(phi_eg, atom_of == "C")),
  O = c(population(phi_t2g, atom_of == "O"), population(phi_eg, atom_of == "O"))),
  digits = 3, row.names = FALSE,
  col.names = c("orbital", "degeneracy", "energy (Eh)", "Cr d", "C", "O"))
```

| orbital              | degeneracy | energy (Eh) |  Cr d |     C |      O |
|:---------------------|-----------:|------------:|------:|------:|-------:|
| t2g (HOMO, occupied) |          3 |      -0.354 | 0.727 | 0.118 |  0.155 |
| eg\* (virtual)       |          2 |       0.284 | 0.521 | 0.641 | -0.163 |

Table 6.3: The occupied t₂g and the virtual e_g\* orbital of Cr(CO)₆, as
the members rotated onto Cr 3dxy and 3dz²: energies and Mulliken
populations on Cr d, all C and all O atoms.

``` r

cat(sprintf("t2g coefficients: inner 3dxy %.3f, outer 4dxy %.3f\nelectrons in Cr d functions (Mulliken): %.2f\n",
            phi_t2g[labels == "0 Cr 3dxy"], phi_t2g[labels == "0 Cr 4dxy"],
            sum((cr_mf$make_rdm1() * S)[cr_d, ])))
```

    t2g coefficients: inner 3dxy 0.626, outer 4dxy 0.341
    electrons in Cr d functions (Mulliken): 5.55

The occupied t₂g orbital is about three quarters Cr 3d. The rest sits on
the CO ligands: this is **back-bonding**, metal d electrons shared into
the empty π\* orbitals of CO. The orbital uses both parts of the split d
shell (inner 3d_(xy) and outer 4d_(xy), as PySCF labels them). The empty
e_(g)\* pair is about half Cr d and half carbon: the d_(z²) and
d_(x²−y²) lobes point at the carbon lone pairs and combine with them out
of phase, the antibonding partner of the Cr-C σ bonds. (Mulliken shares
split overlap contributions equally between atoms and can be negative,
as for O here.) The d-richer virtual sets higher up have valence weights
near zero; they are basis-set virtuals, whose presence and energies
depend on the basis. The orbital-energy gap between the two sets is not
the ligand-field excitation energy: HF virtual orbitals lie far too high
(they describe an added electron), so d-d excitations need the
excited-state methods of the [post-HF
page](https://akihav-utu.github.io/Ouroboros/articles/post_hartree_fock.md).
Altogether, the occupied orbitals hold about 5.6 electrons in Cr d
functions, against 0.03 in the O d functions of water.

In the viewer ([Figure 6.1](#fig-crco6-3d)), the buttons switch between
the two Cr d basis functions, the real t₂g orbital built from them, the
empty e_(g)\* orbital, and one Cr f polarisation function (4f−2, the
f_(xyz) shape):

``` r

grid <- list(nx = 50, ny = 50, nz = 50)
v <- NGLVieweR_mole(crco6)
for (f in c("0 Cr 3dxy", "0 Cr 4dxy", "0 Cr 4f-2")) {
  v <- do.call(addBasisFunction, c(list(v, crco6, f, isolevel = 0.05), grid))
}
v <- do.call(addOrbital, c(list(v, cr_mf, orbital = 1, mo_coeff = matrix(phi_t2g, ncol = 1),
                                isolevel = 0.04, name = "t2g HOMO (dxy)"), grid))
v <- do.call(addOrbital, c(list(v, cr_mf, orbital = 1, mo_coeff = matrix(phi_eg, ncol = 1),
                                isolevel = 0.04, name = "eg* virtual (dz2)"), grid))
toggles <- c("t2g HOMO (dxy)" = "t2g HOMO (dxy)", "Cr 3dxy (inner)" = "0 Cr 3dxy",
             "Cr 4dxy (outer)" = "0 Cr 4dxy", "eg* virtual (dz2)" = "eg* virtual (dz2)",
             "Cr 4f-2 (polarisation)" = "0 Cr 4f-2")
for (k in names(toggles)) {
  v <- addVisibilityToggle(v, k, names = toggles[[k]], visible = k == "t2g HOMO (dxy)")
}
v
```

Figure 6.1: Cr(CO)₆ in def2-SVP: the occupied t₂g orbital (dxy member,
isovalue 0.04), the Cr 3dxy and 4dxy basis functions, the virtual e_g\*
orbital and the Cr 4f−2 polarisation function (isovalue 0.05); blue
positive, red negative. The buttons switch the surfaces on and off.

### 6.2 What polarisation does to the density

The difference of the HF densities with and without polarisation
functions, $`\rho(\text{6-31G**}) - \rho(\text{6-31G})`$ at the same
geometry, shows where the extra functions move the electrons
([Figure 6.2](#fig-polarisation-density)). Red marks density gained,
blue density lost (the Ouroboros convention for density differences):

``` r

dens <- lapply(c("6-31g", "6-31g**"), function(b) {
  mf <- scf_RHF(gto_M(atom = water, basis = b, verbose = 0))
  mf$kernel()
  density_cube(mf, nx = 50, ny = 50, nz = 50, margin = 4)
})
delta <- dens[[2]] - dens[[1]]       # same box: same geometry and margin
NGLVieweR_mole(gto_M(atom = water, basis = "6-31g", verbose = 0)) |>
  addCube(delta, isolevel = 0.005, color = c("#d73027", "#4575b4"), name = "difference")
```

Figure 6.2: Change of the HF density of water when polarisation
functions are added, ρ(6-31G\*\*) − ρ(6-31G), at ±0.005 e/bohr³: red
gained, blue lost.

The values at a few points are in [Table 6.4](#tbl-polarisation-points).

``` r

O <- c(0, 0, 0.1173); H <- c(0, 0.7572, -0.4692); u <- (H - O) / sqrt(sum((H - O)^2))
points <- rbind("O-H bond midpoint"          = (O + H) / 2,
                "between the H atoms"        = c(0, 0, -0.4692),
                "lone-pair region of O"      = O + c(0.45, 0, 0.3),
                "above O, away from the H"   = O + c(0, 0, 0.6),
                "0.5 Å beyond H, along O-H"  = H + 0.5 * u)
rho_at <- function(b) {
  m <- gto_M(atom = water, basis = b, verbose = 0)
  mf <- scf_RHF(m)
  mf$kernel()
  density_points(mf, points)                      # points in Å
}
r0 <- rho_at("6-31g")
r2 <- rho_at("6-31g**")
knitr::kable(data.frame(point = rownames(points), r0, r2, change = r2 - r0),
             digits = 4, row.names = FALSE,
             col.names = c("point", "ρ 6-31G", "ρ 6-31G**", "change"))
```

| point                     | ρ 6-31G | ρ 6-31G\*\* |  change |
|:--------------------------|--------:|------------:|--------:|
| O-H bond midpoint         |  0.5141 |      0.5531 |  0.0390 |
| between the H atoms       |  0.2811 |      0.3019 |  0.0208 |
| lone-pair region of O     |  0.4329 |      0.4158 | -0.0171 |
| above O, away from the H  |  0.3128 |      0.2923 | -0.0205 |
| 0.5 Å beyond H, along O-H |  0.0383 |      0.0284 | -0.0099 |

Table 6.4: HF density of water at five points in 6-31G and 6-31G\*\*
(e/bohr³).

The polarisation functions move density into the O-H bonds and into the
H-O-H angle. They take it from the lone-pair side of oxygen and from the
outer side of the hydrogens.

### 6.3 Bond angle and dipole moment

The properties show the effect. Optimised HF geometries
([`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md),
geomeTRIC) and dipole moments from 6-31G to aug-cc-pVTZ
([Table 6.5](#tbl-polarisation-geometry)):

``` r

geo <- do.call(rbind, lapply(c("6-31g", "6-31g*", "6-31g**", "6-31+g*", "cc-pvdz", "cc-pvtz",
                               "aug-cc-pvtz"), function(b) {
  opt <- geomopt_trajectory(scf_RHF(gto_M(atom = water, basis = b, verbose = 0)))
  g <- internal_coordinates(opt$mol, bonds = list(r_OH = c(1, 2)), angles = list(angle = c(2, 1, 3)))
  mf <- scf_RHF(opt$mol)
  mf$kernel()
  data.frame(basis = b, angle = g[["angle"]], r_OH = g[["r_OH"]],
             dipole = sqrt(sum(mf$dip_moment(verbose = 0)^2)))
}))
knitr::kable(rbind(geo, data.frame(basis = "experiment", angle = 104.5, r_OH = 0.9572, dipole = 1.855)),
             digits = c(0, 2, 4, 3), row.names = FALSE,
             col.names = c("basis", "H-O-H angle (°)", "r(O-H) (Å)", "dipole (D)"))
```

| basis       | H-O-H angle (°) | r(O-H) (Å) | dipole (D) |
|:------------|----------------:|-----------:|-----------:|
| 6-31g       |          111.55 |     0.9496 |      2.501 |
| 6-31g\*     |          105.62 |     0.9476 |      2.190 |
| 6-31g\*\*   |          106.05 |     0.9427 |      2.143 |
| 6-31+g\*    |          106.48 |     0.9477 |      2.283 |
| cc-pvdz     |          104.61 |     0.9463 |      2.044 |
| cc-pvtz     |          106.00 |     0.9406 |      1.988 |
| aug-cc-pvtz |          106.32 |     0.9410 |      1.939 |
| experiment  |          104.50 |     0.9572 |      1.855 |

Table 6.5: Optimised HF geometries and dipole moments of water against
the basis set, with the experimental equilibrium structure and dipole
moment.

Without polarisation functions, 6-31G opens the angle to about 112°,
because the oxygen p functions cannot bend towards the bonds. One set of
d functions (6-31G\*) brings it within about one degree of the
large-basis HF value, about 106°. The cc-pVDZ angle is close to
experiment only by a cancellation of errors. The remaining difference
from experiment comes from electron correlation, not from the basis. The
dipole moment falls by about 0.3 D with polarisation; diffuse functions
raise it again a little (6-31+G\* against 6-31G\*). Near the basis-set
limit the HF dipole is still about 0.1 D above experiment, another
correlation effect.

**Summary of the example.** A basis function is a building block, not an
orbital. On a transition metal the d functions form a real, occupied
shell: the occupied orbitals of Cr(CO)₆ hold 5.6 electrons in Cr d
functions. On oxygen they are only polarisation, with 0.03 electrons in
water. Even so, polarisation functions matter: they move density into
the bonds ([Figure 6.2](#fig-polarisation-density)), close the bond
angle of water by about 6° and lower its dipole by 0.3 D
([Table 6.5](#tbl-polarisation-geometry)).

## 7 Cost and accuracy

### 7.1 Energy error against basis size

The HF energy of water for 19 basis sets from four families, as the
error from the HF limit estimated on the [HF
page](https://akihav-utu.github.io/Ouroboros/articles/hartree_fock.html#basis-sets):
−76.067987 Eh, a three-point extrapolation from cc-pVTZ, cc-pVQZ and
cc-pV5Z at the same geometry.

``` r

E_HF_limit <- -76.067987
family_of <- function(b) ifelse(grepl("^sto|^[36]-", b), "Pople",
                         ifelse(grepl("^def2", b), "Karlsruhe (def2)",
                         ifelse(grepl("^pcseg", b), "Jensen (pcseg)", "Dunning (cc)")))
family_cols <- c("Pople" = "#d95f02", "Karlsruhe (def2)" = "#1b9e77",
                 "Dunning (cc)" = "#2166ac", "Jensen (pcseg)" = "#7570b3")
water_bases <- c("sto-3g", "3-21g", "6-31g", "6-31g*", "6-31g**", "6-31+g*", "6-311g**",
                 "6-311++g(2d,2p)", "def2-svp", "def2-svpd", "def2-tzvp", "def2-qzvp",
                 "cc-pvdz", "cc-pvtz", "cc-pvqz", "aug-cc-pvdz", "aug-cc-pvtz",
                 "pcseg-1", "pcseg-2")
cost <- do.call(rbind, lapply(water_bases, function(b) {
  m <- gto_M(atom = water, basis = b, verbose = 0)
  data.frame(basis = b, family = family_of(b), n = m$nao_nr(), energy = scf_RHF(m)$kernel())
}))
cost$error_mEh <- 1000 * (cost$energy - E_HF_limit)

knitr::kable(cost[order(cost$n), ], digits = c(0, 0, 0, 6, 2), row.names = FALSE,
             col.names = c("basis", "family", "functions", "E (Eh)", "E - E(HF limit) (mEh)"))
```

| basis           | family           | functions |    E (Eh) | E - E(HF limit) (mEh) |
|:----------------|:-----------------|----------:|----------:|----------------------:|
| sto-3g          | Pople            |         7 | -74.96302 |               1104.96 |
| 3-21g           | Pople            |        13 | -75.58541 |                482.58 |
| 6-31g           | Pople            |        13 | -75.98397 |                 84.01 |
| 6-31g\*         | Pople            |        18 | -76.00911 |                 58.88 |
| 6-31+g\*        | Pople            |        22 | -76.01626 |                 51.73 |
| 6-31g\*\*       | Pople            |        24 | -76.02261 |                 45.38 |
| def2-svp        | Karlsruhe (def2) |        24 | -75.96098 |                107.00 |
| cc-pvdz         | Dunning (cc)     |        24 | -76.02677 |                 41.21 |
| pcseg-1         | Jensen (pcseg)   |        24 | -76.00366 |                 64.33 |
| 6-311g\*\*      | Pople            |        30 | -76.04641 |                 21.58 |
| def2-svpd       | Karlsruhe (def2) |        39 | -75.97422 |                 93.77 |
| aug-cc-pvdz     | Dunning (cc)     |        41 | -76.04139 |                 26.59 |
| def2-tzvp       | Karlsruhe (def2) |        43 | -76.05900 |                  8.98 |
| 6-311++g(2d,2p) | Pople            |        47 | -76.05611 |                 11.87 |
| cc-pvtz         | Dunning (cc)     |        58 | -76.05713 |                 10.86 |
| pcseg-2         | Jensen (pcseg)   |        58 | -76.05919 |                  8.80 |
| aug-cc-pvtz     | Dunning (cc)     |        92 | -76.06057 |                  7.41 |
| cc-pvqz         | Dunning (cc)     |       115 | -76.06479 |                  3.20 |
| def2-qzvp       | Karlsruhe (def2) |       117 | -76.06674 |                  1.25 |

Table 7.1: HF energy of water in 19 basis sets and its error from the HF
limit (−76.067987 Eh, extrapolated on the HF page), ordered by the
number of basis functions.

``` r

plot_method_comparison(cost, x = "n", y = "error_mEh", colour = "family", colors = family_cols,
                       label = "basis", x_log = TRUE, y_log = TRUE, lines = FALSE,
                       hover = c("basis", "energy"),
                       reference = data.frame(value = 1.6, label = "1 kcal/mol"),
                       xlab = "number of basis functions for water (log scale)",
                       ylab = "E - E(HF limit) (mEh, log scale)")
```

Figure 7.1: Error of the HF energy of water from the HF limit against
the number of basis functions ([Table 7.1](#tbl-cost-water)); the dashed
line is 1.6 mEh (1 kcal/mol).

In [Figure 7.1](#fig-cost-water) the dashed line is 1.6 mEh (1
kcal/mol). Each zeta step lowers the error by roughly a factor of three
to ten: double-zeta sets are tens of mEh above the limit, triple-zeta
sets about 10 mEh, and quadruple-zeta sets 1-3 mEh. The families differ
in detail.

- With 24 functions for water, cc-pVDZ (41 mEh) and 6-31G\*\* (45 mEh)
  give the lowest energies, pcseg-1 (64 mEh) and def2-SVP (107 mEh) the
  highest. Among the triple-zeta sets, def2-TZVP (43 functions, 9.0 mEh)
  and pcseg-2 (58 functions, 8.8 mEh) are better than cc-pVTZ (58
  functions, 10.9 mEh).
- The double-zeta def2-SVP and pcseg-1 have high total energies because
  oxygen gets fewer s primitives (def2-SVP 7s, against 9s in cc-pVDZ and
  10s in 6-31G\*), so the core is described less well. The core holds
  most of the total energy. It changes little in a reaction, so this
  hardly affects the energy *differences* that these sets are made for.
  The cc-pVXZ sets are optimised for correlated total energies, def2 and
  pcseg for molecular (DFT) energies and properties.
- Diffuse functions (def2-SVPD, aug-, `+`) do little for the total
  energy of a neutral molecule. They are there for properties (section
  [6](#sec-functions-3d)).

The total energy is the strictest test. A basis is usually judged by
energy differences and properties, which converge faster.

### 7.2 Time against basis size

Water is too small to time, so the cost is measured on benzene. To
compare like with like, every SCF here runs *direct*: the integrals are
recomputed in each cycle, the usual mode for larger molecules. Otherwise
PySCF keeps the integrals in memory whenever they fit, which makes the
smaller sets disproportionately fast. The chunk is cached; it takes
about a minute and a half:

``` r

benzene <- paste("C 0 1.397 0; C 1.2098 0.6985 0; C 1.2098 -0.6985 0; C 0 -1.397 0;",
                 "C -1.2098 -0.6985 0; C -1.2098 0.6985 0; H 0 2.481 0; H 2.1486 1.2405 0;",
                 "H 2.1486 -1.2405 0; H 0 -2.481 0; H -2.1486 -1.2405 0; H -2.1486 1.2405 0")
benzene_bases <- c("sto-3g", "3-21g", "6-31g*", "6-31g**", "def2-svp", "cc-pvdz",
                   "6-311g**", "aug-cc-pvdz", "def2-tzvp", "cc-pvtz", "pcseg-2")
timing <- do.call(rbind, lapply(benzene_bases, function(b) {
  m <- gto_M(atom = benzene, basis = b, verbose = 0)
  mf <- scf_RHF(m)
  mf$max_memory <- 10          # MB: too little to store the integrals, so direct SCF
  t0 <- Sys.time()
  e <- mf$kernel()
  data.frame(basis = b, n = m$nao_nr(), primitives = m$npgto_nr(), energy = e,
             cycles = mf$cycles, seconds = as.numeric(Sys.time() - t0, units = "secs"))
}))
```

``` r

timing$family <- family_of(timing$basis)
fit <- lm(log(seconds) ~ log(n), data = timing[timing$n >= 90, ])
cat(sprintf("time grows as about n^%.1f (fit from 90 functions on)\n", coef(fit)[2]))
```

    time grows as about n^2.2 (fit from 90 functions on)

``` r

knitr::kable(timing[, c("basis", "n", "primitives", "cycles", "seconds")], digits = 1,
             row.names = FALSE,
             col.names = c("basis", "functions", "primitives", "SCF cycles", "time (s)"))
```

| basis       | functions | primitives | SCF cycles | time (s) |
|:------------|----------:|-----------:|-----------:|---------:|
| sto-3g      |        36 |        108 |          6 |      0.1 |
| 3-21g       |        66 |        108 |          7 |      1.0 |
| 6-31g\*     |        96 |        186 |          8 |      3.6 |
| 6-31g\*\*   |       114 |        204 |          8 |      4.2 |
| def2-svp    |       114 |        186 |          8 |      2.8 |
| cc-pvdz     |       114 |        198 |          8 |      4.0 |
| 6-311g\*\*  |       144 |        234 |          8 |      4.2 |
| aug-cc-pvdz |       192 |        276 |          8 |     10.5 |
| def2-tzvp   |       222 |        324 |          8 |     15.8 |
| cc-pvtz     |       264 |        348 |          8 |     21.5 |
| pcseg-2     |       264 |        378 |          8 |     31.1 |

Table 7.2: Direct SCF of benzene (HF) in eleven basis sets: basis
functions, primitives, SCF cycles and wall time on the machine that
rendered this page.

``` r

timing$seconds <- pmax(timing$seconds, 0.01)   # log axis: STO-3G takes only milliseconds
plot_method_comparison(timing, x = "n", y = "seconds", colour = "family", colors = family_cols,
                       label = "basis", x_log = TRUE, y_log = TRUE, lines = FALSE,
                       hover = c("basis", "primitives", "cycles"),
                       xlab = "number of basis functions for benzene (log scale)",
                       ylab = "SCF time (s, log scale)")
```

Figure 7.2: SCF time of benzene against the number of basis functions
([Table 7.2](#tbl-benzene-timing); log scales).

In [Table 7.2](#tbl-benzene-timing), going from double- to triple-zeta
(114 to 264 functions) costs about four times the time. The measured
growth, about $`n^{1.7}`$, is far below the formal $`n^4`$ of the
two-electron integrals: negligible integrals are skipped, and the time
depends on the shells and primitives as much as on the count of
functions. The number of functions is not the whole story, either. At
the same size, sets with more primitives or a general contraction cost
more: with 114 functions, def2-SVP takes 2.7 s and cc-pVDZ 3.9 s; with
264 functions, cc-pVTZ takes 14 s and pcseg-2 20 s. Timings depend on
the machine and the number of threads; the ratios are what matter.

**Summary of the example.** The error of the HF energy falls by a factor
of three to ten per zeta step ([Figure 7.1](#fig-cost-water)), while the
time grows steeply ([Figure 7.2](#fig-benzene-timing)). At the same
size, the families differ by more than a factor of two in the energy
error and by about 1.4 in time. The total energy is the strictest test;
energy differences and properties converge faster.

## 8 Which basis for which task

### 8.1 Starting points

There is no best basis set, only a basis matched to the question and the
method. [Table 8.1](#tbl-recommendations) gives common starting points.
When a result matters, it should be checked one step up in the basis: DZ
to TZ, or with diffuse functions added.

| task | starting basis | why, and where on these pages |
|----|----|----|
| teaching, quick look, very large systems | STO-3G, 3-21G | qualitative only: angles and dipoles are wrong ([6](#sec-functions-3d)) |
| HF or DFT geometries and vibrational frequencies | def2-SVP, 6-31G\*, pcseg-1 | polarisation functions are essential; geometries converge early ([6](#sec-functions-3d)) |
| DFT reaction energies and barriers | def2-TZVP, pcseg-2 | TZ with polarisation; DZ errors are several kcal/mol |
| benchmark DFT energies | def2-QZVP, pcseg-3 | near the basis-set limit for DFT ([DFT page](https://akihav-utu.github.io/Ouroboros/articles/dft.md)) |
| correlated energies (MP2, CCSD(T)) | cc-pVTZ and cc-pVQZ, extrapolated | the correlation energy converges slowly, about as $`X^{-3}`$; the cc sets are built for this ([post-HF page](https://akihav-utu.github.io/Ouroboros/articles/post_hartree_fock.md)) |
| anions, dipole moments, polarisabilities | aug-cc-pVDZ or larger, def2-SVPD/TZVPD, 6-31+G\* | the tail matters ([1](#sec-sto-gto), [6](#sec-functions-3d)) |
| hydrogen bonds, dispersion, weak complexes | aug-cc-pVTZ, def2-TZVPPD, with a counterpoise correction | diffuse functions and the basis-set superposition error ([post-HF page](https://akihav-utu.github.io/Ouroboros/articles/post_hartree_fock.md), He₂) |
| excited states, Rydberg states | aug-cc-pVDZ and larger, extra diffuse functions | Rydberg orbitals are very diffuse ([post-HF page](https://akihav-utu.github.io/Ouroboros/articles/post_hartree_fock.md), formaldehyde) |
| core properties (core ionisation, core correlation) | cc-pCVXZ | tight functions near the nucleus, where the cusp is ([3](#sec-h-atom)) |
| NMR shieldings | pcSseg-n, or a TZ set with uncontracted tight functions | the property samples the region near the nucleus (pcSseg-n is not in PySCF’s library; it is available from the Basis Set Exchange) |
| elements beyond Kr | def2 with its effective core potential | see below |

Table 8.1: Starting points: which basis set for which task.

### 8.2 Heavy elements: effective core potentials

For heavy atoms the core is large, chemically inert and relativistic.
From Rb onwards, the def2 sets replace the inner electrons by an
**effective core potential** (ECP). In PySCF the ECP must be requested
explicitly with `ecp`. Without it, the def2 valence basis is used for
all electrons, which is wrong. For hydrogen iodide:

``` r

hi_all <- gto_M(atom = "I 0 0 0; H 0 0 1.609", basis = "def2-svp", verbose = 0)
hi_ecp <- gto_M(atom = "I 0 0 0; H 0 0 1.609", basis = "def2-svp",
                ecp = list(I = "def2-svp"), verbose = 0)
c(electrons_without_ecp = hi_all$nelectron, electrons_with_ecp = hi_ecp$nelectron,
  core_electrons_replaced = hi_all$nelectron - hi_ecp$nelectron)
```

      electrons_without_ecp      electrons_with_ecp core_electrons_replaced
                         54                      26                      28 

The ECP replaces the 28 innermost electrons of iodine (1s to 3d) by a
potential. The other 25 electrons of iodine and the one of hydrogen are
treated explicitly.

### 8.3 Rules of thumb

1.  Do not use a basis without polarisation functions for anything
    quantitative (section [6](#sec-functions-3d)).
2.  Use diffuse functions for anions, properties, weak interactions and
    excited states. They are expensive for large molecules and can slow
    down SCF convergence, so add them where they are needed, for example
    only on the electronegative atoms.
3.  Match the basis to the method. DFT converges fast, and TZ is usually
    enough. Correlated methods converge slowly: use TZ at least, and
    extrapolate.
4.  Check convergence one step up the ladder, within one family.
5.  Between basis sets, compare energy differences, not total energies;
    the core error cancels (section [7](#sec-cost)).
6.  For complexes and weak interactions, correct the basis-set
    superposition error with the counterpoise method.

**Summary of the example.** Choose the basis for the task and the method
([Table 8.1](#tbl-recommendations)): polarised double-zeta sets for
geometries, triple-zeta for DFT energies, correlation-consistent sets
with extrapolation for correlated energies, diffuse functions for
anions, properties and excited states, and effective core potentials for
heavy elements. Check any important result one step up the ladder,
within one family.
