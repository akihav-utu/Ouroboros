# Watson-Crick base pairs G.C and A.T inside B-DNA: electrostatic potential,
# hydrogen-bond density shift, and the potential and electric field of the
# pair in the base-pair plane (equipotential contours and field lines), with
# the hydrogen bonds and a faint DNA (show/hide button) as the frame of
# reference.
#
#   Rscript tools/demo_base_pairs.R gc [outdir] [xyzdir]
#   Rscript tools/demo_base_pairs.R at [outdir] [xyzdir]
#
# Geometries: JSCH-2005 benchmark set (Jurecka, Sponer, Cerny, Hobza, PCCP
# 2006, 8, 1985), MP2/TZVPP Watson-Crick pairs from the Benchmark Energy &
# Geometry Database (www.begdb.org; G...C WC(1) molecule id 1012, A...T WC
# id 1014). They are read from xyzdir (gc_pair_jsch2005.xyz,
# at_pair_jsch2005.xyz) or downloaded from begdb.org.
# DNA: PDB 1BNA, the B-DNA dodecamer CGCGAATTCGCG (Drew et al., PNAS 78,
# 2179 (1981), doi:10.1073/pnas.78.4.2179). The QM pair replaces the
# crystal pair DG4:DC21 (G.C) or DA5:DT20 (A.T); the DNA is moved into the
# frame of the QM pair (base-pair plane = xy, purine on the left, minor
# groove at the bottom).
# QM: RHF/6-31G* (Cartesian d, as in the earlier base-pair study), density
# fitting with def2-universal-jkfit. Monomers in the full pair basis (ghost
# partner), so the interaction energy and the density difference are
# counterpoise corrected.
# Run time: about 2 min per pair on a laptop (most of it the potential cube).

suppressMessages({
  library(Ouroboros)
  library(RPySCF)
})
args <- commandArgs(TRUE)
key <- if (length(args) >= 1) args[1] else "gc"
out <- if (length(args) >= 2) args[2] else "."
xyzdir <- if (length(args) >= 3) args[3] else out
stopifnot(key %in% c("gc", "at"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()
tick <- function(...) cat(sprintf("[%5.0f s] ", as.numeric(Sys.time() - t0, units = "secs")),
                          ..., "\n", sep = "")

PAIRS <- list(
  gc = list(file = "gc_pair_jsch2005.xyz", begdb = 1012, title = "G\u00b7C",
            dna = list(c("A", 4), c("B", 21)), e_ref = -32.06,
            labels = c("G:O6", "G:N1", "G:N2", "C:N4", "C:N3", "C:O2",
                       "G:N7", "G:N3", "G:H9", "C:H42", "C:H1")),
  at = list(file = "at_pair_jsch2005.xyz", begdb = 1014, title = "A\u00b7T",
            dna = list(c("A", 5), c("B", 20)), e_ref = -16.86,
            labels = c("A:N6", "A:N1", "T:N3", "T:O4",
                       "A:N7", "A:N3", "A:H9", "T:O2", "T:H1")))
p <- PAIRS[[key]]
KIND <- c(C4H5N3O1 = "DC", C5H5N5O1 = "DG", C5H5N5 = "DA", C5H6N2O2 = "DT")
LETTER <- c(DC = "C", DG = "G", DA = "A", DT = "T")
PURINE <- c("DG", "DA")
GLYCOSIDIC <- c(DC = "N1", DT = "N1", DG = "N9", DA = "N9")
KCAL <- 627.509474  # kcal/mol per Hartree

# ---- 1. geometry, atom names ------------------------------------------------
f <- file.path(xyzdir, p$file)
if (!file.exists(f)) {
  f <- file.path(out, p$file)
  txt <- readLines(sprintf("http://www.begdb.org/temp/%d.xyz", p$begdb), warn = FALSE)
  txt[2] <- sprintf("JSCH-2005 MP2/TZVPP (RI) geometry, www.begdb.org molecule id %d",
                    p$begdb)
  writeLines(txt, f)
}
pair <- guess_bonds(read_xyz(f))
frag <- molecule_fragments(pair)
kinds <- character(2)
for (k in 1:2) {
  b <- pair[frag[[k]], ]
  tb <- table(b$symbol)
  kinds[k] <- KIND[[paste0(names(tb), tb, collapse = "")]]
  # PDB atom names from the RCSB chemical component (hydrogens by position)
  named <- align_molecule(molecule(b$symbol, b$x, b$y, b$z),
                          as_molecule(rcsb_chem_comp(kinds[k])))
  pair$label[frag[[k]]] <- paste0(LETTER[[kinds[k]]], ":", named$label)
  # Kekule bond orders of the component (double bonds drawn as two lines)
  nb <- attr(named, "bonds")
  b0 <- attr(pair, "bonds")
  for (j in which(nb$order == 2)) {
    i1 <- frag[[k]][nb$from[j]]; i2 <- frag[[k]][nb$to[j]]
    b0$order[(b0$from == i1 & b0$to == i2) | (b0$from == i2 & b0$to == i1)] <- 2L
  }
  attr(pair, "bonds") <- b0
}
tick(p$title, ": ", paste(kinds, collapse = " + "), ", ", nrow(pair), " atoms")

# ---- 2. pair frame: plane = xy, purine -> pyrimidine = +x, glycosidic N at -y
X <- as.matrix(pair[c("x", "y", "z")])
heavy <- pair$symbol != "H"
c0 <- colMeans(X[heavy, ])
n <- svd(sweep(X[heavy, ], 2, c0))$v[, 3]
pur <- frag[[which(kinds %in% PURINE)]]
pyr <- frag[[which(!kinds %in% PURINE)]]
e1 <- colMeans(X[intersect(pyr, which(heavy)), ]) - colMeans(X[intersect(pur, which(heavy)), ])
e1 <- e1 - sum(e1 * n) * n
e1 <- e1 / sqrt(sum(e1^2))
cross <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
                          a[1] * b[2] - a[2] * b[1])
e2 <- cross(n, e1)
glyc <- match(paste0(LETTER[kinds], ":", GLYCOSIDIC[kinds]), pair$label)
if (mean(sweep(X[glyc, ], 2, c0) %*% e2) > 0) { n <- -n; e2 <- -e2 }
Y <- sweep(X, 2, c0) %*% cbind(e1, e2, n)
pair$x <- Y[, 1]; pair$y <- Y[, 2]; pair$z <- Y[, 3]
hb <- hydrogen_bonds(pair, between = frag)
print(hb[c("label", "d_DA", "d_HA", "angle")], digits = 4, row.names = FALSE)

# ---- 3. DNA into the pair frame ---------------------------------------------
dna <- rcsb_structure("1BNA")
a <- structure_atoms(dna)
sel <- Reduce(`|`, lapply(p$dna, function(r) a$chain == r[1] & a$resno == as.integer(r[2])))
ref <- molecule(a$element[sel], a$x[sel], a$y[sel], a$z[sel])
fit <- attr(align_molecule(pair, ref, labels = FALSE), "alignment")
tick(sprintf("QM pair on 1BNA %s: heavy-atom RMSD %.2f A", paste(vapply(p$dna, paste,
     "", collapse = ""), collapse = ":"), fit$rmsd))
dna <- transform_structure(dna, fit$rotation, fit$translation, inverse = TRUE)

# ---- 4. RHF/6-31G* (DF): pair and counterpoise monomers ---------------------
rhf <- function(ghost) {
  m <- pair
  m$ghost <- ghost
  mol <- gto_M(atom = as_atom(m), basis = "6-31g*", cart = TRUE, verbose = 0L)
  mf <- pyscf_import("scf")$RHF(mol)$density_fit(auxbasis = "def2-universal-jkfit")
  mf$conv_tol <- 1e-9
  mf$kernel()
  stopifnot(isTRUE(mf$converged))
  mf
}
mf_pair <- rhf(rep(FALSE, nrow(pair)))
mf_part <- lapply(1:2, function(k) rhf(!seq_len(nrow(pair)) %in% frag[[k]]))
e_int <- (mf_pair$e_tot - mf_part[[1]]$e_tot - mf_part[[2]]$e_tot) * KCAL
tick(sprintf("E_pair %.8f Eh; E_int(CP) %.2f kcal/mol (CCSD(T)/CBS %.2f)",
             mf_pair$e_tot, e_int, p$e_ref))

# ---- 5. cubes and fields ------------------------------------------------------
res <- 0.35  # Bohr
rho <- density_cube(mf_pair, resolution = res, margin = 5)
pot <- mep_cube(mf_pair, resolution = res, margin = 5)
tick("density and potential cubes ", paste(rho$n, collapse = " x "))
# colour domain and contrast from the surface itself. The surface is
# transparent (0.55) so that the base-pair sticks show through; NGL draws its
# back faces opaque (opaqueBack), so the sticks are seen against the far,
# coloured wall and the colours stay strong. The faint DNA (depthWrite =
# FALSE) is drawn after it by the hook, so it is not covered (mep_colors(): +-95 % area
# quantile of |V|, gamma so that the area-median |V| is halfway out)
mc <- mep_colors(rho, pot, isolevel = 0.001)
tick(sprintf("ESP colours: domain +-%.1f kcal/mol, gamma %.2f (area-median |V| %.1f)",
             mc$domain[2] * KCAL, mc$gamma, mc$median * KCAL))
drho <- density_difference(mf_pair, mf_part, resolution = res, margin = 4)
tick(sprintf("density difference %+.4f .. %+.4f e/bohr^3", min(drho$data), max(drho$data)))
# potential of the whole pair in the base-pair plane, over a box around its
# centre, nothing masked: contours and field lines are continuous and run
# inside the bases as well, where they end at the nuclei (every nucleus is a
# source of the field)
LEVELS <- c(-60, -40, -20, -10, -5, 5, 10, 20, 40, 60)  # kcal/mol
ext <- c(max(abs(pair$x)), max(abs(pair$y))) + 2.5
plane <- mep_plane(mf_pair, pair, spacing = 0.12, extent = ext)
lines <- field_lines(plane, separation = 0.6, min_length = 1.2, stop_points = pair,
                     stop_radius = 0.3)
tick(sprintf("potential plane %d x %d (box %.1f x %.1f A); %d field lines",
             length(plane$u), length(plane$v), 2 * ext[1], 2 * ext[2], length(lines)))

# ---- 6. viewers: one per picture, shown together by NGLVieweR_gallery() ------
pair_sele <- paste(vapply(p$dna, function(r) paste0(r[2], ":", r[1]), ""), collapse = " or ")
# The DNA is the frame of reference in every picture: a faint cartoon that
# does not write depth, so it never hides what lies behind it, and the other
# nucleotides, fainter than the helix; those in front of the pair (towards
# the viewer, z > 0 in the pair frame) fainter still. All parts are named
# "DNA", so one button hides them together. The DNA does not count for the
# zoom, which fits the pair and what is drawn on it.
da <- structure_atoms(dna)
da <- da[!da$atom %in% c("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'") &
           da$element != "H" & da$resname %in% c("DA", "DC", "DG", "DT"), ]
side <- aggregate(z ~ chain + resno, data = da, FUN = mean)
side$key <- paste0(side$resno, ":", side$chain)
side <- side[!side$key %in% vapply(p$dna, function(r) paste0(r[2], ":", r[1]), ""), ]
tick(sprintf("other nucleotides: %d in front of the pair, %d behind", sum(side$z > 0),
             sum(side$z <= 0)))
add_dna <- function(w) {
  w <- addStructure(w, dna, representation = "cartoon", color = "#8C9DB5", ligands = FALSE,
                    material = "glass", param = list(opacity = 0.20, depthWrite = FALSE),
                    name = "DNA")
  for (front in c(FALSE, TRUE)) {
    keys <- side$key[(side$z > 0) == front]
    if (!length(keys)) next
    w <- addStructure(w, dna, representation = "licorice", color = "#8C9DB5", ligands = FALSE,
                      param = list(sele = paste0("nucleic and not backbone and (",
                                                 paste(keys, collapse = " or "), ")"),
                                   opacity = if (front) 0.06 else 0.10, radiusSize = 0.12,
                                   depthWrite = FALSE),
                      name = "DNA")
  }
  addVisibilityToggle(w, "DNA", names = "DNA")
}
# The pair with its labelled atoms and hydrogen bonds, seen face-on in the
# pair frame (base-pair plane = screen plane, purine on the left, minor
# groove at the bottom)
lab_idx <- match(p$labels, pair$label) - 1L
pair_view <- function() {
  NGLVieweR_mole(pair, representation = "ball+stick",
                 param = list(radiusSize = 0.09, aspectRatio = 2.2, multipleBond = "offset"),
                 view = diag(3)) |>
    NGLVieweR::addRepresentation("label", param = list(
      sele = paste0("@", paste(lab_idx, collapse = ",")), labelType = "text",
      labelText = stats::setNames(as.list(p$labels), lab_idx), color = "black",
      zOffset = 1.5, attachment = "middle-center", radiusType = "size",
      radiusSize = 0.8, showBackground = FALSE)) |>
    NGLVieweR::stageParameters(backgroundColor = "white") |>
    add_dna() |>
    addHydrogenBonds(pair, hb)
}
lev_lab <- sub("-", "\u2212", format(LEVELS, trim = TRUE))
views <- list(
  # the ESP surface, with a button for its colour scale (rwb or GaussView)
  pair_view() |>
    addMep(density = rho, potential = pot, isolevel = 0.001, domain = mc$domain,
           colorScale = mc$scales$rwb, opacity = 0.55, material = "matte") |>
    addColorScaleToggle(mc$scales),
  pair_view() |>
    addCube(drho, isolevel = 0.002, color = c("red", "blue"), opacity = 0.7,
            name = "density shift", digits = 3),
  pair_view() |>
    addContours(plane, LEVELS / KCAL, labels = lev_lab) |>
    addFieldLines(lines))
titles <- paste(p$title, c("electrostatic potential", "hydrogen-bond density shift",
                           "potential and field"))
captions <- c(
  sprintf(paste0("RHF/6-31G* potential on the \u03c1 = 0.001 e/bohr\u00b3 surface, ",
                 "\u00b1%.0f kcal/mol (95 %% of the area), ",
                 "contrast \u03b3 = %.2f: red = electron-rich (\u2212), ",
                 "blue = electron-poor (+)"), mc$domain[2] * KCAL, mc$gamma),
  paste0("\u0394\u03c1 = \u03c1(pair) \u2212 \u03c1(A) \u2212 \u03c1(B) ",
         "(counterpoise), \u00b10.002 e/bohr\u00b3: red = density gained, ",
         "blue = density lost"),
  paste0("Potential of the pair in the base-pair plane: contours \u00b15, 10, 20, ",
         "40, 60 kcal/mol (red \u2212, blue +), cut at the box; black lines: the ",
         "electric field (force on a + charge), from + to \u2212, ending at the ",
         "nuclei"))
g <- NGLVieweR_gallery(views, titles = titles, captions = captions, ncol = 3,
                       hint = paste("Click a picture to view it above. The DNA (PDB 1BNA)",
                                    "is the frame of reference. Buttons at the top left of the viewer:",
                                    "Hide/Show DNA, and the colour scale of the potential surface",
                                    "(rwb or GaussView). Key r resets the view."))
library(htmltools)
hbtxt <- paste(sprintf("%s %.2f/%.2f \u00c5", hb$label, hb$d_DA, hb$d_HA), collapse = "; ")
doc <- tagList(
  div(style = "font-family: sans-serif; max-width: 1200px; margin: auto;",
      tags$h2(sprintf("%s Watson\u2013Crick pair in B-DNA (PDB 1BNA)", p$title)),
      tags$p(HTML(paste0(
        "JSCH-2005 MP2/TZVPP pair geometry placed on the crystal pair ",
        pair_sele, " (heavy-atom RMSD ", sprintf("%.2f", fit$rmsd), " &Aring;). ",
        "RHF/6-31G* with density fitting; counterpoise interaction energy ",
        sprintf("%.2f", e_int), " kcal/mol (CCSD(T)/CBS ", p$e_ref, "). ",
        "Hydrogen bonds D&middot;&middot;&middot;A / H&middot;&middot;&middot;A: ", hbtxt,
        ". Dashes: H&middot;&middot;&middot;A, labelled with the H&middot;&middot;&middot;A ",
        "distance in &Aring;."))), g))
html <- save_html_page(doc, file.path(out, sprintf("dna_base_pair_%s.html", key)),
                       title = sprintf("%s base pair in B-DNA", p$title))
tick(sprintf("wrote %s (%.1f MB)", basename(html), file.size(html) / 1e6))

# ---- 7. table -------------------------------------------------------------------
tab <- data.frame(pair = key, hbond = hb$label, d_DA = round(hb$d_DA, 3),
                  d_HA = round(hb$d_HA, 3), angle = round(hb$angle, 1),
                  E_int_CP_kcal = round(e_int, 2), E_ref_kcal = p$e_ref,
                  rmsd_1BNA = round(fit$rmsd, 2))
write.csv(tab, file.path(out, sprintf("dna_base_pair_%s.csv", key)), row.names = FALSE)
