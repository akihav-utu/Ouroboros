# Crystals with periodic boundaries: k-points, band structures and lattice constants

The companion pages treat molecules: a finite set of atoms in empty
space. A **crystal** repeats one unit cell without end in three
directions. A periodic calculation still needs only the atoms of one
cell. Its orbitals are labelled by a wave vector **k** from the
**Brillouin zone**, the calculation samples a finite set of
**k-points**, and each k-point gives a set of orbital energies; together
they form the **bands**. Section [2](#sec-concepts) explains these ideas
with a chain of atoms before the silicon calculations use them. Terms
with a dotted underline show a short explanation when the mouse rests on
them.

This page works through examples with silicon (a semiconductor) and
aluminium (a metal), PBE and PySCF’s periodic code (`pyscf.pbc`), called
from R through RPySCF:

1.  [Conventional and primitive cells](#sec-cells): the cubic cell of
    the crystallographer and the smallest cell, which has a quarter of
    the atoms.
2.  [Bands, Brillouin zones and k-points](#sec-concepts): what they are,
    shown with a one-dimensional chain of atoms (no calculation needed),
    and what they imply: metals and insulators, band gaps, and why
    metals need more k-points.
3.  [k-point sampling](#sec-kpoints): how the energy converges with the
    number of k-points, what the primitive cell saves, and why metals
    need more k-points and a smeared occupation.
4.  [Band structure and density of states](#sec-bands): the bands along
    lines through the Brillouin zone, the band gap of silicon, and the
    nearly free electrons of aluminium.
5.  [Lattice constant and bulk modulus](#sec-eos): the equation of state
    of silicon.
6.  [The electron density](#sec-density): the valence density of silicon
    in 3D, and the bond charge.
7.  [Dopants](#sec-dopants): phosphorus and boron in a silicon
    supercell, and where the extra electron or the hole goes.
8.  [More crystals](#sec-more): cohesive and lattice energies of other
    crystals, computed in the same way.

The 3D views are NGLVieweR widgets: drag to rotate, scroll to zoom. The
graphs are plotly: hover for values, drag to zoom, double-click to
reset. R code is shown in blue-edged blocks, its printed output in
yellow-edged blocks.

Units: on this page energies of solids are in **eV** (1 eV = 96.485
kJ/mol = 0.036749 Eh), as is usual for band structures and cohesive
energies; total energies are in Hartree (Eh). Distances are in Ångström
(Å), wave vectors in Å⁻¹ (including the factor 2π).

``` r

library(RPySCF)      # PySCF from R
library(Ouroboros)   # crystals, cells, bands, plots and viewers
library(plotly)

pbc_dft <- pyscf_import("pbc.dft")
pbc_scf <- pyscf_import("pbc.scf")
mol_dft <- pyscf_import("dft")

# Ouroboros plot functions return ggplot2 figures for papers; here, on a
# web page, they return interactive plotly versions instead
options(Ouroboros.interactive = TRUE)

hartree_ev <- 27.211386246           # eV per Eh
```

## 1 Conventional and primitive cells

Silicon has the diamond structure: two interpenetrating face-centred
cubic (fcc) lattices, shifted by a quarter of the cube diagonal.
Ouroboros comes with a COD record of silicon (Crystallography Open
Database entry 9011998, from a precision measurement of the lattice
constant).
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
reads it; `expand = "cell"` gives all atoms of the unit cell.

``` r

f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
si_conv <- read_cif(f, expand = "cell")
si_conv
```

    <ouroboros_molecule> Silicon (COD 9011998): Si8, 8 atoms, no bonds
     symbol            x            y        z label formal_charge ghost
         Si 0.000000e+00 0.000000e+00 0.000000    Si             0 FALSE
         Si 3.325492e-16 2.715470e+00 2.715470    Si             0 FALSE
         Si 2.715470e+00 1.662746e-16 2.715470    Si             0 FALSE
         Si 2.715470e+00 2.715470e+00 0.000000    Si             0 FALSE
         Si 4.073206e+00 4.073206e+00 1.357735    Si             0 FALSE
         Si 4.073206e+00 1.357735e+00 4.073206    Si             0 FALSE
         Si 1.357735e+00 4.073206e+00 4.073206    Si             0 FALSE
         Si 1.357735e+00 1.357735e+00 1.357735    Si             0 FALSE

The CIF describes the **conventional cell**, the cube with edge *a* =
5.4309 Å that shows the cubic symmetry. It holds 8 atoms. Its lattice is
face-centred (the space-group symbol starts with F), so the cube
contains 4 lattice points. The smallest cell that repeats the crystal,
the **primitive cell**, holds one lattice point and only 2 atoms.
[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md)
finds it from the centring: the vectors (**b**+**c**)/2, (**a**+**c**)/2
and (**a**+**b**)/2 span a rhombohedron with 60° angles and a quarter of
the volume.

``` r

si_prim <- primitive_cell(si_conv)
cells <- lapply(list(conventional = si_conv, primitive = si_prim), function(m) {
  ce <- attr(m, "cell")
  data.frame(atoms = nrow(m), a = ce$a, b = ce$b, c = ce$c,
             alpha = ce$alpha, beta = ce$beta, gamma = ce$gamma, volume = ce$volume)
})
cells <- cbind(cell = names(cells), do.call(rbind, cells))
```

``` r

knitr::kable(cells, row.names = FALSE, digits = c(0, 0, 4, 4, 4, 2, 2, 2, 3),
             col.names = c("cell", "atoms", "a", "b", "c", "α", "β", "γ", "V"))
```

| cell         | atoms |      a |      b |      c |   α |   β |   γ |       V |
|:-------------|------:|-------:|-------:|-------:|----:|----:|----:|--------:|
| conventional |     8 | 5.4309 | 5.4309 | 5.4309 |  90 |  90 |  90 | 160.186 |
| primitive    |     2 | 3.8403 | 3.8403 | 3.8403 |  60 |  60 |  60 |  40.047 |

Table 1.1: The conventional and primitive cells of silicon: number of
atoms, cell lengths (Å), angles (°) and volume (Å³).

The crystal is the same, as [Figure 1.1](#fig-cells) shows: the
nearest-neighbour distance, 2.3517 Å, is the same in both, and the
primitive cell’s volume is exactly a quarter of the cube’s. Fewer atoms
per cell make every periodic calculation cheaper; section
[3.2](#sec-kpoints-cells) measures how much.

``` r

NGLVieweR_gallery(
  list(NGLVieweR_crystal(si_conv), NGLVieweR_crystal(si_prim)),
  titles = c("Conventional cell", "Primitive cell"),
  labels = c("Silicon, conventional cell (8 atoms)", "Silicon, primitive cell (2 atoms)"))
```

Figure 1.1: Silicon in its conventional cubic cell (8 atoms, with the
images of the atoms on the faces, edges and corners) and in its
primitive cell (2 atoms). The box is the unit cell; the two colours are
the two fcc sublattices. Click a picture to load it into the viewer.

[`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md)
turns a crystal into a PySCF `Cell`: the atoms, the lattice vectors, a
basis set and a pseudopotential. Periodic Gaussian-basis calculations in
PySCF usually use the GTH (Goedecker-Teter-Hutter) pseudopotentials,
which replace the core electrons (1s, 2s, 2p of Si), and the matching
GTH basis sets. Here: PBE pseudopotentials and the
double-zeta-plus-polarisation basis gth-dzvp.

``` r

cell <- pyscf_cell(si_prim, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
c(atoms = cell$natm, electrons = cell$nelectron, basis_functions = cell$nao)
```

              atoms       electrons basis_functions
                  2               8              26 

## 2 Bands, Brillouin zones and k-points

### 2.1 A chain of atoms

The ideas are easiest to see in one dimension: a long chain of identical
atoms, a distance $`a`$ apart, each with one orbital and one electron
(think of hydrogen atoms, or of the s orbitals of sodium). An electron
can hop to a neighbouring atom; the energy gained is the **hopping
integral** $`t`$ (here $`t`$ = 1 eV), the analogue of the resonance
integral $`\beta`$ of Hückel theory.

Because every cell looks the same, the orbitals can be chosen so that
moving by one cell only changes their phase:
$`\psi_k(x + a) = e^{ika}\,\psi_k(x)`$. This is **Bloch’s theorem**. The
number $`k`$, the **wave vector** (crystal momentum), says how fast the
phase turns from cell to cell. Since $`e^{ika}`$ does not change when
$`k`$ grows by $`2\pi/a`$, all different orbitals have $`k`$ between
$`-\pi/a`$ and $`\pi/a`$: this interval is the **Brillouin zone**, and
$`2\pi/a`$ is the spacing of the **reciprocal lattice**. For the chain
the Bloch orbitals are simply $`\psi_k = \sum_j e^{ikja}\phi_j`$ (with
$`\phi_j`$ the orbital of atom $`j`$), and their energies form a
**band**:

``` math
\varepsilon(k) = -2t\cos(ka).
```

At $`k = 0`$ all atoms are in phase (fully bonding, $`-2t`$); at the
zone edge $`k = \pm\pi/a`$ neighbours alternate in sign (fully
antibonding, $`+2t`$). A real crystal is finite, but large: with $`N`$
cells repeated periodically, exactly $`N`$ values of $`k`$ are allowed,
evenly spaced over the zone. The k-points of a calculation are such a
set. A calculation with $`N`$ k-points describes a crystal that repeats
after $`N`$ cells, and the energy per cell is the average over the
k-points.

Each orbital holds two electrons. With one electron per atom, half of
the $`N`$ orbitals are filled: those with $`|k| < \pi/2a`$. The highest
occupied energy is the **Fermi energy** $`E_F`$ (here 0). There are
empty orbitals just above it, so an electron can be moved by a tiny
amount of energy, which an electric field provides: this half-filled
band is a **metal**.

### 2.2 Two atoms per cell: a band gap

Now let the bonds alternate, shorter and longer, so that the hopping
integrals alternate between $`t_1`$ = 1.25 eV and $`t_2`$ = 0.75 eV (as
in polyacetylene). The repeating cell is now a pair of atoms, twice as
long, and the Brillouin zone is half as wide ($`|k| < \pi/2a`$). The
cell has two orbitals, so there are two bands,

``` math
\varepsilon_\pm(k) = \pm\,\left|t_1 + t_2\,e^{-2ika}\right|,
```

a bonding and an antibonding one. With equal bonds ($`t_1 = t_2`$) they
are just the band of the simple chain folded back into the smaller zone
(dashed in [Figure 2.1](#fig-chain)). With unequal bonds they split at
the zone edge: between the two bands lies a **band gap** of
$`2|t_1 - t_2|`$ = 1 eV in which no orbitals exist. The two electrons
per cell fill the lower band exactly. The highest occupied state, the
top of the valence band (VBM), and the lowest empty one, the bottom of
the conduction band (CBM), are separated by the gap. An electric field
cannot move the electrons without lifting them across the gap: the chain
has become a **semiconductor** or **insulator**.

``` r

# A chain of atoms (spacing 1), one orbital per atom: teaching code.
t_hop <- 1; t1 <- 1.25; t2 <- 0.75                     # hopping integrals (eV)
band1 <- function(k) -2 * t_hop * cos(k)                 # one atom per cell
band2 <- function(k, s) s * Mod(t1 + t2 * exp(-2i * k))  # two atoms per cell, s = -1, +1
gamma_mesh <- function(n, half_width) {                  # n k-points, Gamma-centred
  k <- 2 * half_width * (0:(n - 1)) / n
  ifelse(k >= half_width, k - 2 * half_width, k)
}
k1 <- seq(-pi, pi, length.out = 400)
k2 <- seq(-pi / 2, pi / 2, length.out = 400)
m1 <- gamma_mesh(8, pi)                                  # 8 cells of one atom
m2 <- gamma_mesh(4, pi / 2)                              # 4 cells of two atoms
```

``` r

occ_col <- c(occupied = "#2166AC", empty = "#B2182B")
pan1 <- plot_ly() |>
  add_lines(x = k1 / pi, y = band1(k1), color = I("grey60"), name = "band", hoverinfo = "skip") |>
  add_markers(x = m1 / pi, y = band1(m1),
              color = I(ifelse(abs(m1) < pi / 2 - 1e-9, occ_col[["occupied"]], occ_col[["empty"]])),
              marker = list(size = 9), hovertemplate = "k = %{x:.3f} π/a<br>E = %{y:.3f} eV<extra></extra>") |>
  add_lines(x = c(-1, 1), y = c(0, 0), line = list(dash = "dash", color = "grey40", width = 1),
            hoverinfo = "skip") |>
  layout(xaxis = list(title = "k (π/a)", range = c(-1.05, 1.05)), yaxis = list(title = "E (eV)"))
pan2 <- plot_ly() |>
  add_lines(x = k2 / pi, y = 2 * abs(cos(k2)), line = list(dash = "dash", color = "grey70"),
            hoverinfo = "skip") |>
  add_lines(x = k2 / pi, y = -2 * abs(cos(k2)), line = list(dash = "dash", color = "grey70"),
            hoverinfo = "skip") |>
  add_lines(x = k2 / pi, y = band2(k2, -1), color = I(occ_col[["occupied"]]), hoverinfo = "skip") |>
  add_lines(x = k2 / pi, y = band2(k2, 1), color = I(occ_col[["empty"]]), hoverinfo = "skip") |>
  add_markers(x = c(m2, m2) / pi, y = c(band2(m2, -1), band2(m2, 1)),
              color = I(rep(occ_col, each = length(m2))), marker = list(size = 9),
              hovertemplate = "k = %{x:.3f} π/a<br>E = %{y:.3f} eV<extra></extra>") |>
  layout(xaxis = list(title = "k (π/a)", range = c(-0.55, 0.55)))
subplot(pan1, pan2, nrows = 1, shareY = TRUE, titleX = TRUE, titleY = TRUE, margin = 0.04) |>
  layout(showlegend = FALSE, margin = list(t = 45), annotations = list(
    list(text = "<b>One atom per cell: a metal</b>", x = 0, y = 1, xref = "paper", yref = "paper",
         xanchor = "left", yanchor = "bottom", showarrow = FALSE),
    list(text = "<b>Two atoms per cell: a gap</b>", x = 0.52, y = 1, xref = "paper",
         yref = "paper", xanchor = "left", yanchor = "bottom", showarrow = FALSE)))
```

Figure 2.1: Bands of a chain of atoms (hopping 1 eV, atom spacing a).
Left: one atom per cell, one electron per atom: a half-filled band, a
metal; the Fermi energy is at 0. Right: alternating bonds (1.25 and 0.75
eV), two atoms per cell: the Brillouin zone is half as wide, the band
folds (dashed: equal bonds) and splits at the zone edge, a gap opens,
and the filled lower band makes an insulator. Blue: occupied, red:
empty; points: the k-points of a crystal of 8 atoms repeated
periodically.

Where the **Fermi level** lies decides the character of a crystal. In a
metal it cuts through a band. In a semiconductor or insulator it lies in
the gap; at zero temperature anywhere between VBM and CBM, at room
temperature near the middle of the gap for a pure crystal. Dopants move
it towards one band edge (section [7](#sec-dopants)). That is why band
structures of semiconductors are usually drawn with the VBM as zero, and
those of metals with the Fermi level as zero, as on this page. The size
of the gap sorts the solids: metals have none, semiconductors up to
about 3 eV (Si 1.17 eV, GaAs 1.52 eV), insulators more (diamond 5.5 eV,
NaCl about 9 eV). Light with a photon energy below the gap passes
through: diamond and salt are transparent, silicon is opaque to visible
light but transparent in the infrared.

### 2.3 Sampling the Brillouin zone: insulators and metals

The energy per cell is an average over the Brillouin zone. A calculation
approximates it by the average over its k-points, and how fast that
converges depends on whether the crystal has a gap. In an insulator
every band is full, so the average is over smooth, periodic functions of
$`k`$. For those, the average over evenly spaced points converges
exponentially with their number. In a metal the occupation jumps from
full to empty at the Fermi energy (in three dimensions, on the **Fermi
surface**). Each mesh catches this edge at a different place, so the
average converges slowly and irregularly. The usual cure is a
**smeared** occupation: the step is replaced by a smooth Fermi-Dirac
function, as at a fictitious electronic temperature. The sum then
converges quickly again, to a slightly shifted value, which is why the
smearing width should be small. [Figure 2.2](#fig-chain-convergence)
shows the three cases for the chain.

``` r

# Energy per atom of the chain from n k-points, against the exact average
fermi_dirac <- function(e, mu, sigma) 1 / (1 + exp((e - mu) / sigma))
energy_metal <- function(n) {                       # one electron per atom, sharp edge
  k <- gamma_mesh(n, pi)
  f <- ifelse(abs(abs(k) - pi / 2) < 1e-9, 1, ifelse(abs(k) < pi / 2, 2, 0))
  mean(f * band1(k))
}
energy_smeared <- function(n, sigma = 0.2) {        # Fermi-Dirac occupations, width sigma
  e <- band1(gamma_mesh(n, pi))
  mu <- uniroot(function(m) mean(2 * fermi_dirac(e, m, sigma)) - 1, c(-3, 3), tol = 1e-13)$root
  mean(2 * fermi_dirac(e, mu, sigma) * e)
}
energy_insulator <- function(n) mean(band2(gamma_mesh(n, pi / 2), -1))  # 2 electrons per 2 atoms
exact <- c(metal = -4 / pi, smeared = energy_smeared(20000), insulator = energy_insulator(20000))
conv1d <- do.call(rbind, lapply(2:40, function(n) data.frame(
  n = n, case = c("metal (sharp Fermi edge)", "metal, smeared (σ = 0.2 eV)", "insulator (gap 1 eV)"),
  error = 1000 * abs(c(energy_metal(n) - exact[["metal"]], energy_smeared(n) - exact[["smeared"]],
                       energy_insulator(n) - exact[["insulator"]])))))
conv1d <- conv1d[conv1d$error > 1e-6, ]               # below plotting precision
```

``` r

plot_method_comparison(conv1d, x = "n", y = "error", colour = "case", y_log = TRUE,
                       colors = c("metal (sharp Fermi edge)" = "#B2182B",
                                  "metal, smeared (σ = 0.2 eV)" = "#E08214",
                                  "insulator (gap 1 eV)" = "#2166AC"),
                       xlab = "number of k-points n", ylab = "|E − E(exact)| (meV/atom)")
```

Figure 2.2: Error of the energy per atom of the chain against the number
of k-points (log scale). The insulator (two atoms per cell, gap 1 eV)
converges exponentially; the metal with a sharp Fermi edge slowly and
irregularly (the mesh hits the edge exactly when n is a multiple of 4);
smearing the occupations (σ = 0.2 eV) restores fast convergence, to a
slightly shifted value.

The same behaviour appears in the real calculations: silicon (a
semiconductor) converges exponentially in section
[3.1](#sec-kpoints-mesh), aluminium (a metal) irregularly in section
[3.3](#sec-kpoints-metal).

### 2.4 Three dimensions

In a crystal the cell has three vectors $`\mathbf a_1, \mathbf a_2,
\mathbf a_3`$ and the wave vector three components. The reciprocal
lattice is spanned by vectors $`\mathbf b_j`$ with
$`\mathbf a_i\cdot\mathbf b_j = 2\pi\,\delta_{ij}`$, and the Brillouin
zone is the region of reciprocal space closer to $`\mathbf k = 0`$
(called Γ) than to any other reciprocal lattice point. In one dimension
that is the interval $`|k| < \pi/a`$; in three dimensions a polyhedron
([Figure 2.3](#fig-bz)). Its surfaces are where the bands split and gaps
open, as at the end of the chain’s zone. Points of high symmetry on it
have letters: X, L, W, K for the fcc lattice of silicon and aluminium.

A **k-point mesh** of n × n × n points samples the zone for energies,
densities and densities of states. A **band structure** shows the
energies $`\varepsilon_n(\mathbf k)`$ along straight lines between the
special points, because a full 3D plot is not possible; the lines are
chosen to pass through the band extrema that matter.
[`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md)
gives the standard path for the lattice of a cell (fcc, bcc, simple
cubic and hexagonal are recognised from the cell vectors),
[`brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/brillouin_zone.md)
constructs the zone, and
[`NGLVieweR_brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_brillouin_zone.md)
draws it with the path, the special points and the reciprocal lattice
vectors **b**₁, **b**₂, **b**₃:

``` r

path <- kpath(si_prim, npoints = 150)
attr(path, "ticks")
```

      label distance
    1     L 0.000000
    2     Γ 1.001925
    3     X 2.158849
    4     W 2.737311
    5     K 3.146346
    6     Γ 4.373449

``` r

graphite <- read_cif(system.file("extdata", "cod", "9011577.cif", package = "Ouroboros"),
                     expand = "cell")
bz <- brillouin_zone(si_prim)
c(vertices = nrow(bz$vertices), edges = nrow(bz$edges), faces = length(bz$faces))
```

    vertices    edges    faces
          24       36       14 

``` r

NGLVieweR_gallery(
  list(NGLVieweR_brillouin_zone(si_prim, path = path),
       NGLVieweR_brillouin_zone(graphite)),
  titles = c("Silicon (fcc)", "Graphite (hexagonal)"),
  labels = c("Brillouin zone of silicon (fcc)", "Brillouin zone of graphite (hexagonal)"))
```

Figure 2.3: First Brillouin zones with the k-point paths of the band
structures (red) and the reciprocal lattice vectors (blue arrows);
distances in 1/Å. Left: silicon (fcc, a truncated octahedron, path
L–Γ–X–W–K–Γ). Right: graphite (hexagonal, a hexagonal prism, path
Γ–M–K–Γ–A–L–H–A). Click a picture to load it into the viewer.

The fcc zone of silicon is a truncated octahedron and the zone of
hexagonal graphite a hexagonal prism. Points of high symmetry on a zone
have letters, a convention from Bouckaert, Smoluchowski and Wigner
(1936): Γ is always the zone centre; the other letters name face
centres, edge midpoints and corners, and differ from lattice to lattice.
[`special_kpoints()`](https://akihav-utu.github.io/Ouroboros/reference/special_kpoints.md)
lists them for a cell ([Table 2.1](#tbl-special-points)).

``` r

sp_si <- special_kpoints(si_prim)
sp_gr <- special_kpoints(graphite)
# coordinates as simple fractions (denominators 1, 2, 3, 4, 8)
as_fraction <- function(x) {
  for (d in c(1, 2, 3, 4, 8)) {
    n <- round(x * d)
    if (abs(n / d - x) < 1e-9) return(if (d == 1) as.character(n) else paste0(n, "/", d))
  }
  format(x, digits = 4)
}
frac <- function(sp) sprintf("(%s)", apply(sp[c("f1", "f2", "f3")], 1, function(v)
  paste(vapply(v, as_fraction, ""), collapse = ", ")))
```

``` r

knitr::kable(rbind(
  data.frame(zone = "silicon (fcc)", point = sp_si$point, position = sp_si$position,
             coordinates = frac(sp_si), k = sprintf("%.3f", sp_si$k)),
  data.frame(zone = "graphite (hexagonal)", point = sp_gr$point, position = sp_gr$position,
             coordinates = frac(sp_gr), k = sprintf("%.3f", sp_gr$k))),
  col.names = c("zone", "point", "where on the zone", "(b₁, b₂, b₃)", "|k| (1/Å)"),
  align = "lllll")
```

| zone | point | where on the zone | (b₁, b₂, b₃) | \|k\| (1/Å) |
|:---|:---|:---|:---|:---|
| silicon (fcc) | Γ | zone centre | (0, 0, 0) | 0.000 |
| silicon (fcc) | X | centre of a square face (along a cube axis) | (1/2, 0, 1/2) | 1.157 |
| silicon (fcc) | L | centre of a hexagonal face (along a body diagonal) | (1/2, 1/2, 1/2) | 1.002 |
| silicon (fcc) | W | corner where two hexagons and a square meet | (1/2, 1/4, 3/4) | 1.293 |
| silicon (fcc) | K | middle of an edge between two hexagons | (3/8, 3/8, 3/4) | 1.227 |
| silicon (fcc) | U | middle of an edge between a hexagon and a square | (5/8, 1/4, 5/8) | 1.227 |
| graphite (hexagonal) | Γ | zone centre | (0, 0, 0) | 0.000 |
| graphite (hexagonal) | M | centre of a rectangular side face (in the basal plane) | (1/2, 0, 0) | 1.472 |
| graphite (hexagonal) | K | corner of the hexagon in the basal plane | (1/3, 1/3, 0) | 1.700 |
| graphite (hexagonal) | A | centre of the hexagonal top face | (0, 0, 1/2) | 0.468 |
| graphite (hexagonal) | L | middle of an edge of the top hexagon (above M) | (1/2, 0, 1/2) | 1.545 |
| graphite (hexagonal) | H | corner of the top hexagon (above K) | (1/3, 1/3, 1/2) | 1.763 |

Table 2.1: Special points of the Brillouin zones of silicon (fcc) and
graphite (hexagonal): where they lie, their coordinates in units of the
reciprocal lattice vectors b₁, b₂, b₃ of the cell, and their distance
from Γ (1/Å).

A path such as L–Γ–X–W–K–Γ is read as straight lines from point to
point: L to Γ, Γ to X, X to W, and so on. The lines from Γ run along the
directions of highest symmetry of the crystal: Γ–X along a cube axis,
Γ–L along a body diagonal, Γ–K along a face diagonal (these lines have
Greek names of their own: Δ, Λ and Σ). Band maxima and minima usually
lie on them; silicon’s conduction-band minimum lies on Γ–X (section
[4](#sec-bands)). In the hexagonal zone, Γ–M–K–Γ runs in the basal
plane, the plane of graphite’s layers, and Γ–A runs perpendicular to it,
along the stacking direction; A–L–H–A repeats the in-plane triangle on
the top face. The letters are also used for states: “the X point” or
“the Γ point” of a band structure means the energy at that **k**.

In three dimensions the band edges need not lie at the same **k**. If
the VBM and the CBM are at the same k-point, the gap is **direct**; if
not, **indirect**. The difference matters for light: a photon carries
almost no momentum on the scale of the Brillouin zone, so it can only
lift an electron vertically in a band structure. Across an indirect gap
a lattice vibration (phonon) must supply the momentum, which makes
absorption and emission weak. That is why GaAs (direct) is used for
lasers and LEDs, and silicon (indirect) for solar cells only as thick,
light-trapping layers. What follows from the bands, in short:

- **Metal or not**: a band crossing the Fermi level makes a metal; a gap
  makes a semiconductor or insulator.
- **Cost**: each k-point is a full set of orbitals, so the cost of a
  calculation grows with the number of k-points; metals need more of
  them, and smearing.
- **Optics**: the gap sets the absorption edge; a direct or indirect gap
  decides how strongly light is absorbed and emitted near it.
- **Transport**: the curvature of a band at its edge gives the effective
  mass of electrons or holes; flat bands mean heavy carriers.

## 3 k-point sampling

### 3.1 Convergence with the k-point mesh

The k-points are taken on a regular n × n × n mesh over the Brillouin
zone (`cell$make_kpts()`; PySCF’s meshes include the zone centre Γ). The
energy per cell is the average over the mesh, and it converges to the
exact average over the zone as n grows. For an insulator such as silicon
it converges exponentially. Each mesh below is a full SCF calculation
(PBE). The **cohesive energy**, the energy to take the crystal apart
into free atoms, uses one free silicon atom computed with the same basis
and pseudopotential (spin-polarised, two unpaired electrons as in the ³P
ground state). The calculations take about 2.5 minutes, so the chunk is
cached.

``` r

kscan <- local({
  atom <- gto_M(atom = "Si 0 0 0", basis = "gth-dzvp", pseudo = "gth-pbe", spin = 2L,
                verbose = 0L)
  af <- mol_dft$UKS(atom)
  af$xc <- "pbe"
  e_atom <- af$kernel()
  out <- do.call(rbind, lapply(1:6, function(n) {
    t0 <- Sys.time()
    kpts <- cell$make_kpts(c(n, n, n))
    mf <- pbc_dft$KRKS(cell, kpts)
    mf$xc <- "pbe"
    e <- mf$kernel()
    data.frame(n = n, k_points = nrow(as.matrix(kpts)), energy = e / cell$natm,
               time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }))
  out$e_atom <- e_atom
  out
})
```

The error of a mesh falls by a roughly constant factor per step in n, so
the **k-point limit** can be estimated from the last three meshes with
the three-point exponential formula, the same formula that
[`cbs_extrapolate()`](https://akihav-utu.github.io/Ouroboros/reference/cbs_extrapolate.md)
uses for Hartree-Fock energies against the basis-set cardinal number:

``` r

E_limit <- cbs_extrapolate(kscan$energy[4:6], X = 4:6, type = "hf")
kscan$cohesive <- (kscan$e_atom - kscan$energy) * hartree_ev
kscan$error_meV <- (kscan$energy - E_limit) * hartree_ev * 1000
E_coh <- (kscan$e_atom[1] - E_limit) * hartree_ev
c(E_limit_Eh_per_atom = E_limit, E_coh_eV = E_coh)
```

    E_limit_Eh_per_atom            E_coh_eV
              -3.931642            4.404220 

``` r

knitr::kable(data.frame(mesh = sprintf("%d × %d × %d", kscan$n, kscan$n, kscan$n),
                        k_points = kscan$k_points, energy = sprintf("%.6f", kscan$energy),
                        cohesive = sprintf("%.3f", kscan$cohesive),
                        error = sprintf("%.1f", kscan$error_meV),
                        time = sprintf("%.1f", kscan$time)),
             col.names = c("mesh", "k-points", "E (Eh/atom)", "E_coh (eV/atom)",
                           "error (meV/atom)", "time (s)"), align = "lrrrrr")
```

| mesh      | k-points | E (Eh/atom) | E_coh (eV/atom) | error (meV/atom) | time (s) |
|:----------|---------:|------------:|----------------:|-----------------:|---------:|
| 1 × 1 × 1 |        1 |   -3.609470 |          -4.363 |           8766.7 |     10.3 |
| 2 × 2 × 2 |        8 |   -3.883712 |           3.100 |           1304.2 |     15.9 |
| 3 × 3 × 3 |       27 |   -3.920082 |           4.090 |            314.6 |     31.1 |
| 4 × 4 × 4 |       64 |   -3.928181 |           4.310 |             94.2 |     57.2 |
| 5 × 5 × 5 |      125 |   -3.930517 |           4.374 |             30.6 |     74.8 |
| 6 × 6 × 6 |      216 |   -3.931276 |           4.394 |              9.9 |   1383.4 |

Table 3.1: Silicon (primitive cell, PBE/gth-dzvp) on n × n × n k-point
meshes: energy per atom (Eh), cohesive energy (eV/atom), error per atom
against the k-point limit (meV) and wall-clock time of the SCF (s).

``` r

kd <- data.frame(n = kscan$n, cohesive = kscan$cohesive, error = kscan$error_meV,
                 mesh = sprintf("%d×%d×%d", kscan$n, kscan$n, kscan$n), crystal = "silicon")
p_coh <- plot_method_comparison(kd, x = "n", y = "cohesive", colour = "crystal",
                                colors = c(silicon = "#2166AC"), lines = TRUE, hover = "mesh",
                                reference = E_coh, ylab = "E_coh (eV/atom)")
p_err <- plot_method_comparison(kd, x = "n", y = "error", colour = "crystal",
                                colors = c(silicon = "#2166AC"), lines = TRUE, hover = "mesh",
                                y_log = TRUE, reference = 1,
                                xlab = "k-point mesh n (n × n × n)",
                                ylab = "E − E(limit) (meV/atom)")
# the labels of the reference lines, just above the lines at the right
ref_label <- function(text, y, yref) {
  list(text = text, x = 6, y = y, xref = "x", yref = yref, xanchor = "right",
       yanchor = "bottom", yshift = 2, showarrow = FALSE, font = list(size = 11))
}
subplot(style(p_coh, showlegend = FALSE), style(p_err, showlegend = FALSE), nrows = 2,
        shareX = TRUE, titleY = TRUE, heights = c(0.55, 0.45)) |>
  layout(annotations = list(ref_label("k-point limit", E_coh, "y"),
                            ref_label("1 meV/atom", log10(1), "y2")))
```

Figure 3.1: Convergence of silicon with the k-point mesh. Top: cohesive
energy, with the k-point limit (dashed). Bottom: error of the energy per
atom against the limit, on a log scale; the dashed line marks 1
meV/atom.

With the Γ point alone (n = 1), silicon is not even bound: the cohesive
energy is -4.36 eV/atom. A single k-point samples the bands at one place
only, the zone centre, where the occupied bands lie lowest and highest
in turn, and that is far from the average. The error then falls by a
factor of about 3 per step in n ([Table 3.1](#tbl-kpoints),
[Figure 3.1](#fig-kpoints)). The 6 × 6 × 6 mesh is 10 meV/atom from the
limit, and the cohesive energy at the limit is 4.40 eV/atom (the
experimental value is 4.63 eV/atom; PBE with a larger basis and plane
waves gives about 4.55). The cost grows with the number of k-points, n³:
the 6 × 6 × 6 calculation takes about 87 times as long as 2 × 2 × 2.

Metals converge much more slowly, because the occupation jumps at the
Fermi surface; they need denser meshes and a smearing of the occupations
(`pyscf_import("pbc.scf")$addons$smearing_()`).

### 3.2 Primitive or conventional cell?

The same calculation can be done in the conventional cell with 8 atoms.
Its Brillouin zone is a quarter as large, so a coarser mesh samples it
as densely. A fair measure of sampling is the number of **k-points per
reciprocal atom**, the number of k-points times the number of atoms in
the cell. The 2 × 2 × 2 mesh of the 8-atom cell gives 8 × 8 = 64, the 4
× 4 × 4 mesh of the 2-atom cell 64 × 2 = 128; equal values mean an
equally dense sampling of the crystal. The conventional cell is cached
as well (about 2 minutes):

``` r

cscan <- local({
  cell8 <- pyscf_cell(si_conv, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
  do.call(rbind, lapply(1:3, function(n) {
    t0 <- Sys.time()
    kpts <- cell8$make_kpts(c(n, n, n))
    mf <- pbc_dft$KRKS(cell8, kpts)
    mf$xc <- "pbe"
    e <- mf$kernel()
    data.frame(n = n, k_points = nrow(as.matrix(kpts)), energy = e / cell8$natm,
               time = as.numeric(difftime(Sys.time(), t0, units = "secs")),
               basis_functions = cell8$nao)
  }))
})
```

``` r

both <- rbind(
  data.frame(cell = "primitive (2 atoms)", n = kscan$n, k_points = kscan$k_points,
             kpra = kscan$k_points * 2, error = kscan$error_meV, time = kscan$time),
  data.frame(cell = "conventional (8 atoms)", n = cscan$n, k_points = cscan$k_points,
             kpra = cscan$k_points * 8, error = (cscan$energy - E_limit) * hartree_ev * 1000,
             time = cscan$time))
both$mesh <- sprintf("%d×%d×%d", both$n, both$n, both$n)
# time the primitive cell needs for the accuracy of the conventional 3x3x3
# mesh (interpolated on log scales between its meshes)
err_c3 <- both$error[both$cell == "conventional (8 atoms)" & both$n == 3]
time_c3 <- both$time[both$cell == "conventional (8 atoms)" & both$n == 3]
time_p <- exp(approx(log(kscan$error_meV), log(kscan$time), xout = log(err_c3))$y)
```

``` r

knitr::kable(both[c("cell", "mesh", "k_points", "kpra", "error", "time")], row.names = FALSE,
             digits = c(0, 0, 0, 0, 1, 1),
             col.names = c("cell", "mesh", "k-points", "k-points × atoms", "error (meV/atom)",
                           "time (s)"))
```

| cell | mesh | k-points | k-points × atoms | error (meV/atom) | time (s) |
|:---|:---|---:|---:|---:|---:|
| primitive (2 atoms) | 1×1×1 | 1 | 2 | 8766.7 | 10.3 |
| primitive (2 atoms) | 2×2×2 | 8 | 16 | 1304.2 | 15.9 |
| primitive (2 atoms) | 3×3×3 | 27 | 54 | 314.6 | 31.1 |
| primitive (2 atoms) | 4×4×4 | 64 | 128 | 94.2 | 57.2 |
| primitive (2 atoms) | 5×5×5 | 125 | 250 | 30.6 | 74.8 |
| primitive (2 atoms) | 6×6×6 | 216 | 432 | 9.9 | 1383.4 |
| conventional (8 atoms) | 1×1×1 | 1 | 8 | 1313.1 | 20.9 |
| conventional (8 atoms) | 2×2×2 | 8 | 64 | 107.2 | 55.7 |
| conventional (8 atoms) | 3×3×3 | 27 | 216 | 13.0 | 156.7 |

Table 3.2: Silicon in the primitive and the conventional cell
(PBE/gth-dzvp): k-points, k-points per reciprocal atom (k-points ×
atoms), error of the energy per atom against the k-point limit of
[Table 3.1](#tbl-kpoints) (meV) and time (s).

``` r

cols <- c("primitive (2 atoms)" = "#2166AC", "conventional (8 atoms)" = "#B2182B")
p1 <- plot_method_comparison(both, x = "kpra", y = "error", colour = "cell", colors = cols,
                             hover = "mesh", x_log = TRUE, y_log = TRUE,
                             ylab = "E − E(limit) (meV/atom)")
p2 <- plot_method_comparison(both, x = "kpra", y = "time", colour = "cell", colors = cols,
                             hover = "mesh", x_log = TRUE, y_log = TRUE,
                             xlab = "k-points × atoms in the cell", ylab = "time (s)")
subplot(p1, style(p2, showlegend = FALSE), nrows = 2, shareX = TRUE, titleY = TRUE)
```

Figure 3.2: Primitive and conventional cell of silicon against the
sampling density (k-points × atoms in the cell). Top: error of the
energy per atom against the k-point limit. Bottom: time of the SCF. Both
axes are logarithmic.

At the same sampling density the conventional-cell meshes come out
somewhat more accurate here ([Table 3.2](#tbl-cells-compare),
[Figure 3.2](#fig-cells-compare), top). The cubic mesh of the 8-atom
cell is a different set of k-points in the same Brillouin zone, and for
silicon it happens to give a smaller error for the same number of
k-points × atoms. Each of its k-points costs much more, though. The
8-atom cell has four times the basis functions (104 against 26) and four
times the plane-wave grid. To reach the accuracy of the conventional 3 ×
3 × 3 mesh (13 meV/atom, 157 s), the primitive cell needs about 689 s
(interpolated between its meshes, bottom panel), so it is about 0.2
times faster at equal accuracy. The advantage should grow where the cost
per k-point rises more steeply with the number of atoms (larger basis
sets, hybrid functionals). The conventional cell is still useful for
pictures, for supercells (defects, dopants, surfaces) and for magnetic
orders that need a larger cell.

### 3.3 A metal: aluminium

Section [2.3](#sec-chain-sampling) showed with the chain why a metal
converges slowly: its occupation jumps at the Fermi surface, and each
mesh catches the jump differently. The calculations below therefore use
Fermi-Dirac occupations smeared over σ = 0.01 Eh (0.27 eV), with PySCF’s
`smearing_()`.

Aluminium is the simplest metal for this: face-centred cubic like
silicon’s lattice, one atom (three valence electrons) in the primitive
cell (COD 9008460). The meshes from 4 × 4 × 4 to 10 × 10 × 10 take about
3.5 minutes (cached):

``` r

al_prim <- primitive_cell(read_cif(system.file("extdata", "cod", "9008460.cif",
                                               package = "Ouroboros"), expand = "cell"))
cell_al <- pyscf_cell(al_prim, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
c(atoms = cell_al$natm, electrons = cell_al$nelectron, basis_functions = cell_al$nao)
```

              atoms       electrons basis_functions
                  1               3              13 

``` r

alscan <- local({
  atom <- gto_M(atom = "Al 0 0 0", basis = "gth-dzvp", pseudo = "gth-pbe", spin = 1L,
                verbose = 0L)
  af <- mol_dft$UKS(atom)
  af$xc <- "pbe"
  e_atom <- af$kernel()
  out <- do.call(rbind, lapply(c(4, 5, 6, 7, 8, 10), function(n) {
    t0 <- Sys.time()
    mf <- pbc_dft$KRKS(cell_al, cell_al$make_kpts(c(n, n, n)))
    mf$xc <- "pbe"
    mf <- pbc_scf$addons$smearing_(mf, sigma = 0.01, method = "fermi")
    e <- mf$kernel()
    data.frame(n = n, k_points = n^3, energy = e,
               time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }))
  out$cohesive <- (e_atom - out$energy) * hartree_ev
  out
})
```

``` r

knitr::kable(data.frame(mesh = sprintf("%d × %d × %d", alscan$n, alscan$n, alscan$n),
                        k_points = alscan$k_points,
                        cohesive = sprintf("%.3f", alscan$cohesive),
                        change = sprintf("%.0f", 1000 * (alscan$cohesive -
                                                           alscan$cohesive[nrow(alscan)])),
                        time = sprintf("%.1f", alscan$time)),
             col.names = c("mesh", "k-points", "E_coh (eV/atom)", "change (meV/atom)",
                           "time (s)"), align = "lrrrr")
```

| mesh         | k-points | E_coh (eV/atom) | change (meV/atom) | time (s) |
|:-------------|---------:|----------------:|------------------:|---------:|
| 4 × 4 × 4    |       64 |           2.963 |              -284 |     11.0 |
| 5 × 5 × 5    |      125 |           3.141 |              -107 |     18.6 |
| 6 × 6 × 6    |      216 |           3.349 |               101 |     33.1 |
| 7 × 7 × 7    |      343 |           3.300 |                53 |     54.7 |
| 8 × 8 × 8    |      512 |           3.254 |                 6 |     88.4 |
| 10 × 10 × 10 |     1000 |           3.248 |                 0 |    211.2 |

Table 3.3: Aluminium (primitive cell, PBE/gth-dzvp, Fermi-Dirac smearing
σ = 0.01 Eh) on n × n × n k-point meshes: cohesive energy (eV/atom), its
change against the 10 × 10 × 10 mesh (meV/atom) and time (s).

``` r

conv <- rbind(
  data.frame(crystal = "silicon (semiconductor)", n = kscan$n[kscan$n >= 3],
             change = 1000 * (kscan$cohesive[kscan$n >= 3] - E_coh)),
  data.frame(crystal = "aluminium (metal)", n = alscan$n,
             change = 1000 * (alscan$cohesive - alscan$cohesive[nrow(alscan)])))
plot_method_comparison(conv, x = "n", y = "change", colour = "crystal",
                       colors = c("silicon (semiconductor)" = "#2166AC",
                                  "aluminium (metal)" = "#B2182B"),
                       reference = 0, xlab = "k-point mesh n (n × n × n)",
                       ylab = "E_coh − E_coh(reference) (meV/atom)")
```

Figure 3.3: Cohesive energy against the k-point mesh for silicon
(relative to its extrapolated k-point limit) and aluminium (relative to
its 10 × 10 × 10 value, with smearing). Silicon converges smoothly from
below; aluminium oscillates.

The contrast is the point of [Figure 3.3](#fig-al-kpoints). Silicon’s
cohesive energy rises steadily towards its limit. Aluminium’s jumps: the
6 × 6 × 6 mesh overshoots the 10 × 10 × 10 value by 101 meV/atom, and 4
× 4 × 4 falls 284 meV/atom short ([Table 3.3](#tbl-al-kpoints)), because
each mesh cuts the Fermi surface differently. With smearing the
oscillation dies out by 8 × 8 × 8; without it, metals often need far
denser meshes. A converged value cannot be extrapolated from a metal’s
meshes the way silicon’s was. It has to be checked by going denser. The
cohesive energy at 10 × 10 × 10 is 3.25 eV/atom (experiment 3.39
eV/atom).

## 4 Band structure and density of states

### 4.1 Bands along lines through the Brillouin zone

The path of [Figure 2.3](#fig-bz) (section [2.4](#sec-3d)) runs through
the special points L, Γ, X, W, K and back to Γ.
[`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md)
takes a converged k-point calculation and computes the orbital energies
at the path’s k-points without changing the density (`mf$get_bands()`, a
non-self-consistent step). The SCF only has to sample the zone well
enough for the density: 4 × 4 × 4 here.
[`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md)
does the same on a denser mesh (12 × 12 × 12, 1728 k-points) and
broadens each level with a Gaussian of width 0.2 eV. The energies are
given relative to the valence-band maximum (VBM). The chunk is cached
(about 2.5 minutes):

``` r

bd <- local({
  t0 <- Sys.time()
  mf <- pbc_dft$KRKS(cell, cell$make_kpts(c(4L, 4L, 4L)))
  mf$xc <- "pbe"
  mf$kernel()
  bands <- band_structure(mf, path)
  dos <- density_of_states(mf, kmesh = c(12, 12, 12), sigma = 0.2,
                           reference = attr(bands, "reference_Eh"))
  list(bands = bands, dos = dos,
       time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
})
bands <- bd$bands
dos <- bd$dos
```

``` r

plot_band_structure(bands, dos, range = c(-13, 6))
```

Figure 4.1: Band structure of silicon (PBE/gth-dzvp) along L–Γ–X–W–K–Γ,
with the density of states (12 × 12 × 12 k-points, Gaussian width 0.2
eV) on the same energy axis. Occupied (valence) bands in blue, empty
(conduction) bands in red; the dashed line is the valence-band maximum.

``` r

g <- attr(bands, "gap")
tk <- attr(bands, "ticks")
G1 <- tk$distance[tk$label == "\u0393"][1]
X1 <- tk$distance[tk$label == "X"][1]
cbm_fraction <- (g$cbm_distance - G1) / (X1 - G1)    # CBM position along Γ-X
width <- -min(bands$energy[bands$occupied])           # valence-band width
gap_at_G <- min(bands$energy[!bands$occupied & abs(bands$distance - G1) < 1e-9])
states_vbm <- approx(dos$energy, dos$states, xout = 0)$y
```

``` r

knitr::kable(data.frame(
  quantity = c("indirect band gap (VBM at Γ, CBM on Γ–X)", "position of the CBM along Γ–X",
               "direct gap at Γ", "valence-band width"),
  PBE = c(sprintf("%.2f", g$gap), sprintf("%.2f", cbm_fraction), sprintf("%.2f", gap_at_G),
          sprintf("%.1f", width)),
  experiment = c("1.17", "0.85", "3.4", "12.5")), col.names = c("", "PBE", "experiment"),
  align = "lrr")
```

|                                          |  PBE | experiment |
|:-----------------------------------------|-----:|-----------:|
| indirect band gap (VBM at Γ, CBM on Γ–X) | 0.61 |       1.17 |
| position of the CBM along Γ–X            | 0.82 |       0.85 |
| direct gap at Γ                          | 2.59 |        3.4 |
| valence-band width                       | 12.0 |       12.5 |

Table 4.1: Band energies of silicon (eV): PBE/gth-dzvp against
experiment (low temperature).

[Figure 4.1](#fig-bands) is the familiar picture of silicon. The four
valence bands (2 atoms × 4 valence electrons = 8 electrons, two per
band) span 12.0 eV, from the bonding s-like band at Γ to the top at Γ,
where three p-like bands meet. The lowest conduction band has its
minimum not at Γ but on the line from Γ to X, at 82 % of the way:
silicon is an **indirect** semiconductor. A photon at the gap energy
cannot lift an electron from the VBM to the conduction-band minimum
(CBM) alone, since the two lie at different **k**, and that is why
silicon absorbs and emits light weakly near its gap (section
[2.4](#sec-3d)). The zero of the plot is the VBM. The Fermi level of
pure silicon lies somewhere in the gap (near its middle at room
temperature), so it is not drawn; for aluminium below, the Fermi level
itself is the zero.

The PBE gap, 0.61 eV, is about half the experimental 1.17 eV
([Table 4.1](#tbl-bands)). This is the **band-gap problem** of semilocal
functionals, not an error of the calculation. The Kohn-Sham orbital
energies are not quasiparticle energies, and PBE has no derivative
discontinuity. Hybrid functionals (e.g. HSE or PBE0), which PySCF’s
periodic code also runs at a higher cost, or GW calculations open the
gap towards experiment. The shapes of the bands and the order of the
states are already right with PBE.

The density of states counts the states per energy. Integrated up to the
VBM it gives 7.99 electrons per cell, the 8 valence electrons, a check
of the normalisation. It vanishes in the gap and has its peaks where the
bands are flat (near X, W and K). The bands and the DOS together took
3822 s.

### 4.2 A metal: aluminium

For a metal,
[`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md)
and
[`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md)
put the zero at the **Fermi level**, which they find from the
occupations of the smeared calculation. Aluminium is the textbook
example of a **nearly free electron** metal: its three valence electrons
move almost as if the ions were not there. The free-electron model gives
each band as
$`\varepsilon(\mathbf k) = \hbar^2|\mathbf k + \mathbf G|^2/2m`$ for the
reciprocal lattice vectors $`\mathbf G`$ (“empty lattice” bands), and
the Fermi energy $`E_F = \hbar^2 k_F^2 / 2m`$ with
$`k_F = (3\pi^2 n)^{1/3}`$ for the electron density $`n`$.
[Figure 4.2](#fig-al-bands) draws these bands dashed under the PBE
bands. The chunk is cached (about 2 minutes):

``` r

albd <- local({
  t0 <- Sys.time()
  mf <- pbc_dft$KRKS(cell_al, cell_al$make_kpts(c(8L, 8L, 8L)))
  mf$xc <- "pbe"
  mf <- pbc_scf$addons$smearing_(mf, sigma = 0.01, method = "fermi")
  mf$kernel()
  bands <- band_structure(mf, kpath(al_prim, npoints = 150))
  dos <- density_of_states(mf, kmesh = c(16, 16, 16), sigma = 0.2,
                           reference = attr(bands, "reference_Eh"))
  list(bands = bands, dos = dos, path = kpath(al_prim, npoints = 150),
       time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
})
```

The free-electron bands come from the k-points of the path and the
reciprocal lattice of the cell. The constant $`\hbar^2/2m`$ is 3.80998
eV Å²:

``` r

L_al <- attr(al_prim, "cell")$vectors
B_al <- 2 * pi * t(solve(L_al))                           # reciprocal vectors (rows), 1/Å
n_el <- 3 / attr(al_prim, "cell")$volume                  # electrons per Å³
k_F <- (3 * pi^2 * n_el)^(1/3)
E_F_free <- 3.80998 * k_F^2                               # eV
G <- as.matrix(expand.grid(-2:2, -2:2, -2:2)) %*% B_al
kp <- as.matrix(albd$path[c("kx", "ky", "kz")])
free <- do.call(rbind, lapply(seq_len(nrow(kp)), function(i) {
  e <- sort(3.80998 * rowSums(sweep(G, 2, kp[i, ], "+")^2))[1:8] - E_F_free
  data.frame(distance = albd$path$distance[i], band = 1:8, energy = e)
}))
bottom <- min(albd$bands$energy)
dos_EF <- approx(albd$dos$energy, albd$dos$dos, xout = 0)$y
c(E_F_free_eV = E_F_free, band_bottom_eV = bottom, DOS_at_EF = dos_EF)
```

       E_F_free_eV band_bottom_eV      DOS_at_EF
        11.6547840    -11.1159134      0.3206495 

``` r

plot_band_structure(albd$bands, albd$dos, range = c(-12, 6), compare = free)
```

Figure 4.2: Band structure of aluminium (PBE/gth-dzvp, smearing σ = 0.01
Eh) along L–Γ–X–W–K–Γ, with the free-electron bands (grey dashed) and
the density of states (16 × 16 × 16 k-points, Gaussian width 0.2 eV).
Energies relative to the Fermi level; blue below it, red above.

``` r

knitr::kable(data.frame(
  quantity = c("bottom of the band (Γ), below E_F", "density of states at E_F"),
  PBE = c(sprintf("%.2f", -bottom), sprintf("%.3f", dos_EF)),
  free = c(sprintf("%.2f", E_F_free), sprintf("%.3f", 3 * 3 / (2 * E_F_free)))),
  col.names = c("", "PBE", "free electrons"), align = "lrr")
```

|                                   |   PBE | free electrons |
|:----------------------------------|------:|---------------:|
| bottom of the band (Γ), below E_F | 11.12 |          11.65 |
| density of states at E_F          | 0.321 |          0.386 |

Table 4.2: Aluminium: PBE band structure against the free-electron model
for three electrons per atom (eV; DOS in states per eV per atom at the
Fermi level).

The PBE bands follow the free-electron parabolas closely
([Figure 4.2](#fig-al-bands)). The lowest band starts 11.1 eV below the
Fermi level at Γ, against 11.7 eV for free electrons
([Table 4.2](#tbl-al-bands)). The crystal potential matters only where
two free-electron bands cross, at the zone boundary (X, W, K): there the
bands split and small gaps open, the first step towards a band
structure. Unlike silicon’s, the DOS has no gap at the Fermi level. Its
shape is close to the free-electron $`\sqrt{E - E_\text{bottom}}`$
curve, with dips and bumps where the bands split. The calculations took
169 s.

## 5 Lattice constant and bulk modulus

The structures so far were the experimental ones. A calculation has its
own equilibrium structure, at the minimum of its energy. For a cubic
crystal that is one number, the lattice constant.
[`scale_cell()`](https://akihav-utu.github.io/Ouroboros/reference/scale_cell.md)
scales the primitive cell of silicon by factors from 0.97 to 1.03
(volumes from 91 % to 109 %), each is a full SCF, and
[`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md)
fits the **Birch-Murnaghan equation of state** to the energies. The fit
gives the equilibrium volume $`V_0`$, the **bulk modulus**
$`B_0 = V\,d^2E/dV^2`$ (the stiffness against uniform compression) and
its pressure derivative $`B_0'`$. The 4 × 4 × 4 mesh keeps this at about
2.5 minutes (cached). Its error ([Table 3.1](#tbl-kpoints)) is mostly a
constant shift of the energy, which the fit does not see; that
assumption was not checked here with a denser mesh.

``` r

eos_points <- do.call(rbind, lapply(seq(0.97, 1.03, by = 0.01), function(f) {
  m <- scale_cell(si_prim, f)
  c4 <- pyscf_cell(m, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
  mf <- pbc_dft$KRKS(c4, c4$make_kpts(c(4L, 4L, 4L)))
  mf$xc <- "pbe"
  data.frame(factor = f, volume = attr(m, "cell")$volume, energy = mf$kernel())
}))
```

``` r

eos <- eos_fit(eos_points$volume, eos_points$energy, atoms = 2)
eos
```

    <ouroboros_eos> Birch-Murnaghan fit to 7 points
      V0 = 42.0494 A^3 per cell (21.0247 per atom), E0 = -7.857371 Eh per cell
      B0 = 84.9 GPa, B0' = 4.16, rms residual 5.8e-07 Eh

``` r

a0 <- (4 * eos$V0)^(1/3)                  # edge of the conventional cube (Å)
a_exp <- attr(si_conv, "cell")$a
# energy cost of a 1 % larger lattice constant (meV/atom)
cost_1pc <- (predict(eos, eos$V0 * 1.01^3) - eos$E0) * 27211.386246 / 2
```

``` r

plot_eos(eos, lattice = function(V) (4 * V)^(1/3), reference = a_exp)
```

Figure 5.1: Equation of state of silicon (PBE/gth-dzvp, 4 × 4 × 4
k-points): energy per atom against the lattice constant of the cubic
cell, with the Birch-Murnaghan fit. Dashed: the calculated minimum;
dotted red: the experimental lattice constant (COD 9011998, room
temperature).

``` r

knitr::kable(data.frame(quantity = c("lattice constant a₀ (Å)", "bulk modulus B₀ (GPa)",
                                     "B₀′"),
                        PBE = c(sprintf("%.3f", a0), sprintf("%.1f", eos$B0),
                                sprintf("%.2f", eos$B0_prime)),
                        experiment = c(sprintf("%.4f", a_exp), "about 98", "about 4.2")),
             col.names = c("", "PBE", "experiment"), align = "lrr")
```

|                         |   PBE | experiment |
|:------------------------|------:|-----------:|
| lattice constant a₀ (Å) | 5.520 |     5.4309 |
| bulk modulus B₀ (GPa)   |  84.9 |   about 98 |
| B₀′                     |  4.16 |  about 4.2 |

Table 5.1: Equilibrium lattice constant (Å), bulk modulus (GPa) and its
pressure derivative for silicon: PBE/gth-dzvp against experiment.

The calculated lattice constant, 5.520 Å, is 1.6 % larger than the
experimental one ([Table 5.1](#tbl-eos), [Figure 5.1](#fig-eos)), and
the bulk modulus, 85 GPa, is smaller than experiment. That is the usual
pattern of PBE, which tends to make bonds a little too long and too
soft; LDA errs the other way. Converged PBE calculations (large basis or
plane waves, dense meshes) give about 5.47 Å, 0.7 % above experiment;
the rest of the difference here is most likely the small gth-dzvp basis
or the 4 × 4 × 4 mesh, which were not converged for this purpose. The
curve is flat near the minimum: a lattice constant 1 % too large costs
only 4.9 meV/atom, which is why lattice constants need well converged
energies. The fit residual is 0.008 meV/atom.

## 6 The electron density

A periodic calculation gives the electron density everywhere in the
crystal.
[`cell_density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/cell_density_cube.md)
takes it on the cell’s grid (PySCF’s uniform grid, closed at the cell
faces) as a cube that the viewers can draw. With GTH pseudopotentials it
is the **valence** density: 4 electrons per silicon atom, without the
core. The difference from the superposition of free, spherical atoms
(`reference = "atoms"`) shows what the bonds do. The conventional cell
gives the clearest picture, with the cubic axes; 2 × 2 × 2 k-points are
enough for the density (about 30 s, cached).

``` r

dens <- local({
  c8 <- pyscf_cell(si_conv, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
  mf <- pbc_dft$KRKS(c8, c8$make_kpts(c(2L, 2L, 2L)))
  mf$xc <- "pbe"
  mf$kernel()
  list(rho = cell_density_cube(mf), drho = cell_density_cube(mf, reference = "atoms"))
})
# electrons in the cell: sum over the grid (without the closing planes) times the voxel volume
n_grid <- dens$rho$n - 1L
voxel <- abs(det(dens$rho$axes))
inside <- function(cube) cube$data[seq_len(n_grid[1]), seq_len(n_grid[2]), seq_len(n_grid[3])]
c(valence_electrons = sum(inside(dens$rho)) * voxel,
  difference = sum(inside(dens$drho)) * voxel,
  max_rho = max(dens$rho$data), max_difference = max(dens$drho$data))
```

    valence_electrons        difference           max_rho    max_difference
         3.200000e+01      8.578982e-04      8.294159e-02      2.948482e-02 

``` r

NGLVieweR_gallery(
  list(NGLVieweR_crystal(si_conv) |>
         addCube(dens$rho, isolevel = 0.05, sign = "positive", color = c("#4393C3", "#4393C3"),
                 opacity = 0.5, name = "valence density", digits = 3),
       NGLVieweR_crystal(si_conv) |>
         addCube(dens$drho, isolevel = 0.015, sign = "positive", color = c("#D6604D", "#D6604D"),
                 opacity = 0.7, name = "density gain", digits = 3) |>
         addCube(dens$drho, isolevel = 0.005, sign = "negative", color = c("#4393C3", "#4393C3"),
                 opacity = 0.4, name = "density loss", digits = 3)),
  titles = c("Valence density", "Density minus free atoms"),
  labels = c("Silicon: valence density", "Silicon: bond charge (density minus free atoms)"))
```

Figure 6.1: Valence density of silicon in the conventional cell
(PBE/gth-dzvp). Left: isosurface of the density at 0.05 e/bohr³. Right:
the density minus the superposition of free, spherical atoms; red: gain
(+0.015 e/bohr³), blue: loss (−0.005 e/bohr³). Click a picture to load
it into the viewer.

The grid holds 32.000 valence electrons per cubic cell, 8 atoms × 4, and
the difference density integrates to 0.0009: the bonds move charge, they
do not create it. The valence density is highest not at the atoms (whose
cores the pseudopotential has removed) but between them, up to 0.083
e/bohr³ near the bond centres. The difference density shows this as the
**bond charge** of the covalent bond: a lobe of gain on each of the four
tetrahedral bonds, taken from the regions behind the atoms and between
the bonds ([Figure 6.1](#fig-density)).

## 7 Dopants

Semiconductors become useful through **dopants**. A phosphorus atom in
place of a silicon atom brings one more valence electron (five instead
of four) than the bonds need: it is a **donor**, and the extra electron
goes into the conduction band (n-type silicon). Boron brings one fewer:
it is an **acceptor**, and leaves a hole in the valence band (p-type).
In real crystals the dopants are dilute (10¹⁵ to 10¹⁹ cm⁻³), and the
extra electron of P is bound to it only loosely, about 45 meV below the
conduction band. That needs supercells of thousands of atoms.

A calculation that fits on this page uses a small periodic supercell:
[`supercell()`](https://akihav-utu.github.io/Ouroboros/reference/supercell.md)
repeats the primitive cell 2 × 2 × 2 times (16 atoms) and
[`dope_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/dope_crystal.md)
replaces the atom nearest its centre. One dopant in 16 sites is 6.25 %,
about 3 × 10²¹ cm⁻³, far beyond real doping. The dopants in neighbouring
supercells are then 7.7 Å apart, so their states overlap into a band,
and the result shows where the electron or the hole goes, not a sharp
level. With 65 or 63 valence electrons the cell has a partly filled
band, so the occupations are smeared (σ = 0.005 Eh).

``` r

si16 <- supercell(si_prim, 2)
si_P <- dope_crystal(si16, "P", host = "Si")
si_B <- dope_crystal(si16, "B", host = "Si")
dopant <- attr(si_P, "properties")$dopants$row      # the same site in both
c(atoms = nrow(si16), dopant_row = dopant)
```

         atoms dopant_row
            16         15 

Each doped cell is one SCF on 2 × 2 × 2 k-points with density fitting,
about 4 minutes (cached), and the DOS is taken on its k-points. The
undoped reference is the primitive cell on 4 × 4 × 4 k-points, which
samples the crystal exactly like the 2 × 2 × 2 mesh of the 16-atom cell.
All DOS are per atom, with the zero at the top of the host valence band
(band 32 of the 16-atom cell, `vbm_band = 32`), and broadened by 0.2 eV.
`project` adds the part of each state on the dopant (Mulliken weights).

``` r

dos_si <- local({
  mf <- pbc_dft$KRKS(cell, cell$make_kpts(c(4L, 4L, 4L)))
  mf$xc <- "pbe"
  mf$kernel()
  density_of_states(mf, sigma = 0.2, vbm_band = 4)
})
```

``` r

dos_P <- local({
  c16 <- pyscf_cell(si_P, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
  mf <- pbc_dft$KRKS(c16, c16$make_kpts(c(2L, 2L, 2L)))$density_fit()
  mf$xc <- "pbe"
  mf <- pbc_scf$addons$smearing_(mf, sigma = 0.005, method = "fermi")
  mf$kernel()
  density_of_states(mf, sigma = 0.2, vbm_band = 32, project = dopant)
})
```

``` r

dos_B <- local({
  c16 <- pyscf_cell(si_B, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
  mf <- pbc_dft$KRKS(c16, c16$make_kpts(c(2L, 2L, 2L)))$density_fit()
  mf$xc <- "pbe"
  mf <- pbc_scf$addons$smearing_(mf, sigma = 0.005, method = "fermi")
  mf$kernel()
  density_of_states(mf, sigma = 0.2, vbm_band = 32, project = dopant)
})
```

``` r

plot_dos(list("Si" = dos_si, "Si with P (n-type)" = dos_P, "Si with B (p-type)" = dos_B),
         per_atom = TRUE, range = c(-3, 3))
```

Figure 7.1: Density of states per atom of silicon, P-doped and B-doped
silicon (one dopant in 16 atoms, PBE/gth-dzvp), with the zero at the top
of the host valence band. Filled: the part on the dopant atom (per atom
of the cell). Dotted: the Fermi levels of the doped crystals. The coarse
k-point sampling (as 4 × 4 × 4 for the primitive cell) and the 0.2 eV
broadening fill in most of silicon’s 0.6 eV gap;
[Figure 4.1](#fig-bands) shows it with 12 × 12 × 12 k-points.

``` r

gap_si <- attr(bands, "gap")$gap
fermi_P <- attr(dos_P, "fermi")
fermi_B <- attr(dos_B, "fermi")
# electrons on the dopant from the projected DOS, below the Fermi level
on_dopant <- function(d) {
  de <- diff(d$energy[1:2])
  sum(d$projected[d$energy <= attr(d, "fermi")]) * de
}
# share of the states at the Fermi level that lies on the dopant
share_at_fermi <- function(d) {
  i <- which.min(abs(d$energy - attr(d, "fermi")))
  d$projected[i] / d$dos[i]
}
c(gap_Si = gap_si, fermi_P = fermi_P, fermi_B = fermi_B,
  electrons_on_P = on_dopant(dos_P), electrons_on_B = on_dopant(dos_B),
  share_P = share_at_fermi(dos_P), share_B = share_at_fermi(dos_B))
```

            gap_Si        fermi_P        fermi_B electrons_on_P electrons_on_B
         0.6102370      0.7067949     -0.3550735      4.9942503      3.0558416
           share_P        share_B
         0.1053630      0.2170107 

``` r

knitr::kable(data.frame(
  crystal = c("Si (PBE gap)", "Si with P (n-type)", "Si with B (p-type)"),
  fermi = c(sprintf("gap %.2f", gap_si), sprintf("%.2f", fermi_P), sprintf("%.2f", fermi_B)),
  electrons = c("", sprintf("%.2f", on_dopant(dos_P)), sprintf("%.2f", on_dopant(dos_B)))),
  col.names = c("", "Fermi level (eV)", "electrons on the dopant"), align = "lrr")
```

|                    | Fermi level (eV) | electrons on the dopant |
|:-------------------|-----------------:|------------------------:|
| Si (PBE gap)       |         gap 0.61 |                         |
| Si with P (n-type) |             0.71 |                    4.99 |
| Si with B (p-type) |            -0.36 |                    3.06 |

Table 7.1: Fermi level of the doped 16-atom cells relative to the top of
the host valence band (eV), against the PBE band gap of silicon
([Table 4.1](#tbl-bands)), and the Mulliken number of electrons on the
dopant (from the projected DOS up to the Fermi level).

The two dopants move the Fermi level in opposite directions
([Figure 7.1](#fig-dopants), [Table 7.1](#tbl-dopants)). With phosphorus
it lies 0.71 eV above the top of the valence band, above the bottom of
the conduction band (the PBE gap is 0.61 eV): the fifth electron
occupies conduction states, and the crystal is n-type and, at this heavy
doping, metallic. The phosphorus-derived states (blue filled) gather at
the bottom of the conduction band. With boron the Fermi level drops to
-0.36 eV, into the valence band: one electron per cell is missing at the
top of the valence band, a hole.

The states at the Fermi level are mostly host states. 11 % (P) and 22 %
(B) of their weight lie on the dopant, more than the 6 % (1 in 16) of a
state spread evenly over the cell. The extra electron, and still more
the hole, gathers somewhat around the dopant, but most of it spreads
over the silicon atoms of the small cell. The Mulliken populations of
the dopants are close to the free atoms: 4.99 electrons on phosphorus (5
in the free atom) and 3.06 on boron (3). In this heavily doped, metallic
cell the extra electron stays partly near the phosphorus, and the hole
partly near the boron. The textbook picture of ionised donors (P⁺) and
acceptors (B⁻) belongs to dilute doping at room temperature, where the
bound electron or hole is released into the bands (Mulliken populations
also depend on the basis set and are qualitative). A sharp donor level
45 meV below the band edge appears only in far larger supercells, where
the dopants are far apart.

## 8 More crystals

The crystals demo of Ouroboros
(`demo("crystals", package = "Ouroboros")`, a separate gallery page)
shows 15 crystals from the COD: molecular crystals, rock salt, covalent
networks, gold, aluminium and doped silicon and germanium. Its captions
give cohesive and lattice energies computed in the same way as above, at
the experimental structures (with the script `tools/crystal_energies.R`
of the source repository; the results are stored in the package).
[Table 8.1](#tbl-more) lists them.

``` r

en <- read.csv(system.file("extdata", "cod", "crystal_energies.csv", package = "Ouroboros"))
unit_text <- ifelse(en$unit == "atom", "eV/atom", paste("kJ/mol per", en$unit))
calc <- ifelse(en$unit == "atom", sprintf("%.2f", en$energy_eV_per_atom),
               sprintf("%.1f", en$energy_kJmol))
calc_value <- ifelse(en$unit == "atom", en$energy_eV_per_atom, en$energy_kJmol)
expt <- ifelse(is.na(en$experiment), "",
               paste0(ifelse(grepl("^about", en$experiment_source), "≈ ", ""), en$experiment))
diff_pc <- ifelse(is.na(en$experiment), "",
                  sprintf("%+.0f %%", 100 * (calc_value / en$experiment - 1)))
knitr::kable(data.frame(crystal = en$name, COD = en$cod, energy = en$kind, basis = en$basis,
                        k_points = en$kmesh, unit = unit_text, PBE = calc, experiment = expt,
                        difference = diff_pc),
             col.names = c("crystal", "COD", "energy", "basis", "k-points", "unit", "PBE",
                           "experiment", "PBE − exp."), align = "lllllrrrr")
```

| crystal | COD | energy | basis | k-points | unit | PBE | experiment | PBE − exp. |
|:---|:---|:---|:---|:---|---:|---:|---:|---:|
| benzene | 2100348 | molecular | GTH-DZVP | 1x1x1 | kJ/mol per molecule | 23.2 | ≈ 50 | -54 % |
| ice | 1011023 | molecular | GTH-TZV2P | 1x1x1 | kJ/mol per molecule | 65.3 | ≈ 59 | +11 % |
| rock_salt | 1000041 | ionic | GTH-DZVP | 4x4x4 | kJ/mol per NaCl | 804.6 | 787 | +2 % |
| quartz | 1526860 | cohesive | GTH-TZV2P | 2x2x2 | kJ/mol per SiO2 | 1736.2 | ≈ 1860 | -7 % |
| gold | 9008463 | cohesive | DZVP-MOLOPT-SR-GTH | 6x6x6 | eV/atom | 2.70 | 3.81 | -29 % |
| aluminium | 9008460 | cohesive | GTH-DZVP | 10x10x10 | eV/atom | 3.25 | 3.39 | -4 % |
| graphite | 9011577 | cohesive | GTH-DZVP | 6x6x2 | eV/atom | 7.46 |  |  |
| diamond | 9011997 | cohesive | GTH-DZVP | 6x6x6 | eV/atom | 7.44 | 7.37 | +1 % |
| silicon | 9011998 | cohesive | GTH-DZVP | 6x6x6 | eV/atom | 4.39 | 4.63 | -5 % |
| germanium | 9011999 | cohesive | GTH-DZVP | 6x6x6 | eV/atom | 3.70 | 3.85 | -4 % |

Table 8.1: Cohesive energies (to free atoms) and lattice energies (to
free ions or rigid molecules) of the crystals of the crystals demo, PBE
with GTH pseudopotentials at the experimental structures, against
experiment. eV/atom for the elements, kJ/mol per formula unit otherwise.
Experimental cohesive energies of the elements: Kittel, Introduction to
Solid State Physics, Table 3.1; rock salt: Born-Haber cycle; quartz:
from the enthalpies of formation at 298 K; ice and benzene: sublimation
enthalpies corrected to 0 K and for zero-point energy. Values marked ≈
are approximate.

These numbers show the strengths and limits of plain PBE. Covalent and
ionic crystals come within a few tenths of an eV per atom of experiment
(slightly underbound with this basis). Gold is underbound, as usual for
PBE. Molecular crystals held together by dispersion (benzene) are far
too weakly bound, because PBE has no dispersion. Ice, held together by
hydrogen bonds, is bound more strongly than experiment.

**Summary.** A periodic calculation needs a cell and a k-point mesh. The
primitive cell holds the fewest atoms and is the cheapest choice. The
energy converges exponentially with the mesh for an insulator: for
silicon, 6 × 6 × 6 is within 10 meV/atom of the limit. Band structures
and densities of states come from a converged calculation in a
non-self-consistent step. They show silicon’s indirect gap, which PBE
underestimates by about half, and aluminium’s nearly free electrons. A
metal converges irregularly with the mesh and needs smearing and denser
meshes. The Brillouin zone shows where the k-point paths run. The
equation of state gives a lattice constant of silicon 1.6 % above
experiment here (PBE tends to be too large), and the density shows the
bond charge of the covalent bonds. A phosphorus or boron atom in a
16-atom supercell moves the Fermi level into the conduction or the
valence band.
