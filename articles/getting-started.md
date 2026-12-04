# Getting started with Ouroboros

Ouroboros draws the results of quantum chemistry calculations, mainly
from ‘RPySCF’, with the NGL viewer through ‘NGLVieweR’. This vignette
follows one small molecule, formaldehyde, from PubChem to orbitals,
charges, the electrostatic potential, vibrations and excited states.

The widgets are interactive: drag to rotate, scroll to zoom, right-drag
to move. Each widget starts with the molecule turned to its principal
axes, so the planar formaldehyde is seen face on.

``` r

library(Ouroboros)
```

``` r

library(RPySCF)
```

## Molecules

Structures come from PubChem, from files (SDF/MOL, XYZ, PDB, molden,
cube) or from PySCF objects. In Ouroboros they are data frames of atoms
in Angstrom, with bonds and a title.

``` r

pubchem_property("formaldehyde", c("MolecularFormula", "IUPACName"),
                 namespace = "name")
#>   CID MolecularFormula    IUPACName
#> 1 712             CH2O formaldehyde
h2co <- pubchem_molecule("formaldehyde")
h2co
#> <ouroboros_molecule> PubChem CID 712: CH2O, 4 atoms, 3 bonds
#>  symbol       x       y       z label formal_charge ghost
#>       O  0.6123  0.0000  0.0000     O             0 FALSE
#>       C -0.6123  0.0000  0.0000     C             0 FALSE
#>       H -1.2000  0.2426 -0.8998     H             0 FALSE
#>       H -1.2000 -0.2424  0.8998     H             0 FALSE
```

A molecule can be shown at once, written to files, or turned into PySCF
input with
[`as_atom()`](https://akihav-utu.github.io/Ouroboros/reference/as_atom.md):

``` r

NGLVieweR_mole(h2co) |> NGLVieweR::stageParameters(backgroundColor = "white")
```

``` r

cat(write_xyz(h2co))
#> 4
#> PubChem CID 712
#> O       0.61230000     0.00000000     0.00000000
#> C      -0.61230000     0.00000000     0.00000000
#> H      -1.20000000     0.24260000    -0.89980000
#> H      -1.20000000    -0.24240000     0.89980000
as_atom(h2co, digits = 4)
#> [1] "O 0.6123 0.0000 0.0000; C -0.6123 0.0000 0.0000; H -1.2000 0.2426 -0.8998; H -1.2000 -0.2424 0.8998"
```

PubChem standardises tautomers, so a record can hold another tautomer
than the one wanted: isoindigo (CID 164610) is stored in an enol-imine
form. Check `pubchem_property(cid, "SMILES")`; if needed, build the
structure from a SMILES with
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md),
which uses RDKit (ETKDG embedding and an MMFF force field) and reports
the double-bond configuration:

``` r

iso <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21", title = "isoindigo")
iso
#> <ouroboros_molecule> isoindigo: C16H10N2O2, 30 atoms, 33 bonds
#>  symbol       x       y       z label formal_charge ghost
#>       O  0.3222  2.5036 -1.0628     O             0 FALSE
#>       C -0.5926  1.7824 -0.7192     C             0 FALSE
#>       N -1.9260  2.1274 -0.8120     N             0 FALSE
#>       C -2.7496  1.0968 -0.3939     C             0 FALSE
#>       C -4.1307  1.1499 -0.3298     C             0 FALSE
#>       C -4.7909  0.0445  0.1991     C             0 FALSE
#>       C -4.0584 -1.0559  0.6657     C             0 FALSE
#>       C -2.6572 -1.0772  0.5891     C             0 FALSE
#>       C -1.9922 -0.0090  0.0098     C             0 FALSE
#>       C -0.5670  0.3536 -0.2045     C             0 FALSE
#>       C  0.5627 -0.3776 -0.1052     C             0 FALSE
#>       C  0.5725 -1.8961 -0.0707     C             0 FALSE
#>       O -0.3536 -2.6818 -0.0725     O             0 FALSE
#>       N  1.9014 -2.2671 -0.1174     N             0 FALSE
#>       C  2.7376 -1.1650 -0.1520     C             0 FALSE
#>       C  4.1205 -1.2077 -0.1609     C             0 FALSE
#>       C  4.7998  0.0061 -0.1090     C             0 FALSE
#>       C  4.0854  1.2094 -0.0250     C             0 FALSE
#>       C  2.6821  1.2182 -0.0150     C             0 FALSE
#>       C  1.9943  0.0209 -0.1268     C             0 FALSE
#> ... (10 more atoms)
attr(iso, "properties")$cip
#> [1] "E"
```

## A calculation

The PubChem geometry comes from a force field. We optimise it at the
RHF/6-31G\* level with geomeTRIC, keeping every step as a frame. The
animation plays the steps once; the changes are small, mainly the C=O
and C-H bond lengths.

``` r

mol <- gto_M(atom = as_atom(h2co), basis = "6-31g*", verbose = 0)
opt <- geomopt_trajectory(scf_RHF(mol))
round(opt$energy, 6)
#> [1] -113.8625 -113.8655 -113.8652 -113.8657 -113.8657 -113.8657 -113.8657
#> [8] -113.8657 -113.8657
NGLVieweR_mole(opt$frames[[1]], representation = NULL) |>
  addTrajectory(opt, timeout = 400, mode = "once") |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

``` r

mol <- opt$mol
```

[`scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/scf_history.md)
runs the SCF and records every cycle:

``` r

mf <- scf_RHF(mol)
history <- scf_history(mf)
history
#>   cycle     e_tot       delta_e    norm_gorb     norm_ddm
#> 1     1 -113.7654            NA 6.585889e-01 1.7736022051
#> 2     2 -113.8129 -4.753660e-02 5.369192e-01 0.7222249140
#> 3     3 -113.8646 -5.168046e-02 4.009969e-02 0.3525154162
#> 4     4 -113.8655 -8.572103e-04 1.756499e-02 0.0553850587
#> 5     5 -113.8656 -1.752162e-04 7.711611e-03 0.0311343242
#> 6     6 -113.8657 -4.565796e-05 1.825222e-03 0.0200876605
#> 7     7 -113.8657 -1.461449e-06 2.452937e-04 0.0032758242
#> 8     8 -113.8657 -2.338442e-08 3.453895e-05 0.0003975140
#> 9     9 -113.8657 -7.016752e-10 6.957332e-06 0.0000945882
```

``` r

plot_scf_history(history)
```

![](getting-started_files/figure-html/scf-plot-1.png)

The plot shows, for each SCF cycle, the change of the total energy from
the previous cycle (\|delta E\|, Hartree) and the norm of the orbital
gradient, on a logarithmic scale. Both fall by several orders of
magnitude within a few cycles: PySCF starts from a superposition of
atomic densities (`minao`) and accelerates convergence with DIIS. The
SCF has converged when \|delta E\| is below `conv_tol` (10⁻⁹ Hartree by
default) and the gradient norm below `conv_tol_grad` (by default the
square root of `conv_tol`, about 3 x 10⁻⁵). A curve that levels off or
oscillates instead points to convergence problems (try `mf$level_shift`,
`mf$damp` or a different initial guess).

## Orbitals

[`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md)
lists the orbitals with their energies, occupations and labels relative
to the HOMO and LUMO, and
[`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md)
draws them as an energy level diagram:

``` r

tab <- mo_table(mf)
tab[tab$label %in% c("HOMO-1", "HOMO", "LUMO", "LUMO+1"), ]
#>    orbital spin     energy  energy_ev occupation  label
#> 7        7 both -0.5399992 -14.694126          2 HOMO-1
#> 8        8 both -0.4353442 -11.846320          2   HOMO
#> 9        9 both  0.1459571   3.971696          0   LUMO
#> 10      10 both  0.2499457   6.801368          0 LUMO+1
```

``` r

plot_mo_levels(mf, n = 3)
```

![](getting-started_files/figure-html/mo-levels-1.png)

Each line is one orbital (occupied in blue, virtual in grey); the labels
count from the HOMO and LUMO, and the gap between them is the HOMO-LUMO
gap (in Hartree-Fock, the virtual orbital energies are too high, so the
gap is larger than the optical gap). For open-shell results the alpha
and beta orbitals are drawn side by side.

[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md)
computes an orbital on a grid with PySCF’s `tools.cubegen` and draws its
positive (blue) and negative (red) lobes as isosurfaces at +-0.05. The
HOMO of formaldehyde is the oxygen lone pair in the molecular plane; the
LUMO is the C=O pi\* orbital, with a node between C and O.

``` r

NGLVieweR_mole(mf) |>
  addOrbital(mf, "HOMO", nx = 40, ny = 40, nz = 40, digits = 3) |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

``` r

NGLVieweR_mole(mf) |>
  addOrbital(mf, "LUMO", nx = 40, ny = 40, nz = 40, digits = 3) |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

The total density, and for open-shell results the spin density, are
drawn with
[`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md).
Any cube file, from PySCF or another program, can be added with
[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
and cubes on the same grid can be combined, e.g.
`orbital_cube(mf, "HOMO")^2` for an orbital density.

## Charges and the electrostatic potential

[`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md)
gives Mulliken charges or, as here, charges from meta-Lowdin
orthogonalised orbitals;
[`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md)
colours the atoms by them (red negative, blue positive) and labels them:

``` r

q <- atomic_charges(mf, "meta_lowdin")
round(q, 3)
#>      O      C      H      H 
#> -0.399  0.249  0.075  0.075
NGLVieweR_mole(mf) |> addAtomValues(q) |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

[`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md)
colours a density isosurface (0.002 e/Bohr³, close to the van der Waals
surface) by the molecular electrostatic potential: red is negative
(electron-rich, here around the oxygen lone pairs), blue positive
(around the hydrogens). The surface is partly transparent, so the
ball-and-stick model shows through.

``` r

w <- NGLVieweR_mole(mf) |> addMep(mf, nx = 40, ny = 40, nz = 40, digits = 3)
attr(w, "mep_domain")   # potential (Hartree/e) at the red and blue ends
#> [1] -0.06065184  0.06065184
w |> NGLVieweR::stageParameters(backgroundColor = "white")
```

## Vibrations

At the optimised geometry,
[`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
gives the harmonic frequencies (cm⁻¹) and normal modes, and
[`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md)
animates one of them; mode 4 is the C=O stretch.

``` r

modes <- harmonic_analysis(mf)
round(modes$freq_wavenumber)
#> [1] 1335 1383 1680 2031 3157 3230
NGLVieweR_mole(mf, representation = NULL) |>
  addNormalMode(mf, modes, mode = 4, amplitude = 0.3) |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

Harmonic Hartree-Fock frequencies are typically about 10% higher than
measured fundamentals; they are often scaled by about 0.9.

## Excited states

Excitation energies and oscillator strengths come from PySCF’s
time-dependent methods, here TDA (configuration interaction singles,
since the reference is Hartree-Fock).
[`td_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md)
collects them and broadens each transition with a Gaussian (full width
at half maximum `fwhm`, in eV):

``` r

td <- pyscf_import("tddft")$TDA(mf)
td$nstates <- 6L
invisible(td$kernel())
spectrum <- td_spectrum(td, fwhm = 0.4)
spectrum
#> <td_spectrum> 6 states, FWHM 0.4 eV
#>  state energy energy_ev wavelength_nm         f
#>      1 0.1760     4.788        258.93 2.324e-11
#>      2 0.3770    10.258        120.87 1.310e-03
#>      3 0.3898    10.607        116.88 2.084e-01
#>      4 0.4314    11.739        105.61 3.577e-01
#>      5 0.4412    12.007        103.26 1.255e-09
#>      6 0.4862    13.231         93.71 2.059e-02
```

``` r

plot_spectrum(spectrum)
```

![](getting-started_files/figure-html/spectrum-plot-1.png)

The grey sticks are the individual transitions, with heights equal to
their oscillator strengths; the blue line is their broadened sum, an
idealised absorption spectrum. The lowest excitation (the n -\> pi\*
transition, from the oxygen lone pair HOMO to the pi\* LUMO) has an
oscillator strength of almost zero: it is symmetry-forbidden, which is
why formaldehyde absorbs only weakly near 300 nm. The strong bands lie
in the vacuum ultraviolet. TDA on Hartree-Fock overestimates excitation
energies; TDDFT (`pyscf_import("tddft") $TDDFT()` on a
[`dft_RKS()`](https://rdrr.io/pkg/RPySCF/man/dft_RKS.html) result) is
usually closer to experiment. Use `td_spectrum(td, unit = "nm")` for a
wavelength axis.

## Results from other programs

Molden files hold the geometry, basis and orbitals and are written by
most programs.
[`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)
reads them with PySCF; the result works in place of `mf`:

``` r

f <- tempfile(fileext = ".molden")
molden_from_scf(mf, f)
orbitals <- molden_load(f)
orbitals
#> <pyscf_molden> CH2O, 4 atoms, 32 AOs, 32 orbitals
NGLVieweR_mole(orbitals) |>
  addOrbital(orbitals, "HOMO-1", nx = 40, ny = 40, nz = 40, digits = 3) |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

## Proteins

Protein structures come from the RCSB PDB and AlphaFold DB, found
through UniProt.
[`uniprot_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
takes a UniProt accession or search text and returns the best
cross-referenced PDB entry (or, with `source = "alphafold"`, the
AlphaFold model, coloured by pLDDT).

``` r

head(uniprot_pdb("P69905"), 3)      # haemoglobin alpha
#>   pdb_id method resolution chains
#> 1   2W72  X-ray       1.07   A, C
#> 2   1IRD  X-ray       1.25      A
#> 3   2DN1  X-ray       1.25      A
crambin <- rcsb_structure("1CRN")   # a small protein, 46 residues
crambin
#> <ouroboros_structure> RCSB PDB 1CRN, PDB, 327 atoms
#>   WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION. PENTAGON RINGS OF WATER MOLECULES IN CRYSTALS OF CRAMBIN
NGLVieweR_structure(crambin, color = "sstruc") |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```

## Interactive use

`orbitalGadget(mf)` opens a Shiny gadget with an orbital menu, an
isovalue slider and representation choices; it returns the widget shown
when “Done” is pressed.

## Citing

Ouroboros draws with the NGL viewer through NGLVieweR, and calculations
run through RPySCF use PySCF. Publications that use Ouroboros should
cite it together with NGL and, where used, RPySCF and PySCF (see
`citation("RPySCF")` and <https://pyscf.org/about.html>) and PubChem.
`citation("Ouroboros")` lists the references with full author lists;
`toBibtex(citation("Ouroboros"))` gives the BibTeX entries:

``` r

citation("Ouroboros")
#> To cite the R package Ouroboros in publications use:
#> 
#>   Havulinna A (2026). _Ouroboros: Molecular Visualisation of Quantum
#>   Chemistry Results with NGLVieweR_. R package version 0.1.0.
#> 
#> Use of AI: This package was co-created with Claude Science.
#> 
#> Calculations run through RPySCF: please cite RPySCF and PySCF (the
#> PySCF references are in citation("RPySCF")):
#> 
#>   Havulinna A (2026). _RPySCF: R Interface to the PySCF Quantum
#>   Chemistry Package_. R package, <https://pyscf.org>.
#> 
#> Ouroboros draws with the NGL viewer; please also cite:
#> 
#>   Rose A, Bradley A, Valasatava Y, Duarte J, Prlić A, Rose P (2018).
#>   "NGL viewer: web-based molecular graphics for large complexes."
#>   _Bioinformatics_, *34*(21), 3755-3758.
#>   doi:10.1093/bioinformatics/bty419
#>   <https://doi.org/10.1093/bioinformatics/bty419>.
#> 
#> Rose A, Hildebrand P (2015). "NGL Viewer: a web application for
#> molecular visualization." _Nucleic Acids Research_, *43*(W1),
#> W576-W579. doi:10.1093/nar/gkv402 <https://doi.org/10.1093/nar/gkv402>.
#> 
#> van der Velden N (2026). _NGLVieweR: Interactive 3D Visualization of
#> Molecular Structures_. doi:10.32614/CRAN.package.NGLVieweR
#> <https://doi.org/10.32614/CRAN.package.NGLVieweR>, R package version
#> 1.5.0.
#> 
#> Structures from PubChem (pubchem_*() functions):
#> 
#>   Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker B,
#>   Thiessen P, Yu B, Zaslavsky L, Zhang J, Bolton E (2025). "PubChem
#>   2025 update." _Nucleic Acids Research_, *53*(D1), D1516-D1525.
#>   doi:10.1093/nar/gkae1059 <https://doi.org/10.1093/nar/gkae1059>.
#> 
#> Kim S, Thiessen P, Bolton E, Bryant S (2015). "PUG-SOAP and PUG-REST:
#> web services for programmatic access to chemical information in
#> PubChem." _Nucleic Acids Research_, *43*(W1), W605-W611.
#> doi:10.1093/nar/gkv396 <https://doi.org/10.1093/nar/gkv396>.
#> 
#> Protein structures (uniprot_*(), rcsb_structure(),
#> alphafold_structure()):
#> 
#>   The UniProt Consortium (2025). "UniProt: the Universal Protein
#>   Knowledgebase in 2025." _Nucleic Acids Research_, *53*(D1),
#>   D609-D617. doi:10.1093/nar/gkae1010
#>   <https://doi.org/10.1093/nar/gkae1010>.
#> 
#> Berman H, others (2000). "The Protein Data Bank." _Nucleic Acids
#> Research_, *28*(1), 235-242. doi:10.1093/nar/28.1.235
#> <https://doi.org/10.1093/nar/28.1.235>.
#> 
#> Varadi M, others (2024). "AlphaFold Protein Structure Database in 2024:
#> providing structure coverage for over 214 million protein sequences."
#> _Nucleic Acids Research_, *52*(D1), D368-D375. doi:10.1093/nar/gkad1011
#> <https://doi.org/10.1093/nar/gkad1011>.
#> 
#> Molecules from SMILES (smiles_molecule()):
#> 
#>   The RDKit contributors (2026). _RDKit: Open-source cheminformatics_.
#>   Cite the release you used, <https://www.rdkit.org>.
#> 
#> Binding sites and quantum chemistry on proteins (binding_site(),
#> interaction_energies(), protein_charges()):
#> 
#>   Westbrook J, Shao C, Feng Z, Zhuravleva M, Velankar S, Young J
#>   (2015). "The chemical component dictionary: complete descriptions of
#>   constituent molecules in experimentally determined 3D macromolecules
#>   in the Protein Data Bank." _Bioinformatics_, *31*, 1274-1278.
#>   doi:10.1093/bioinformatics/btu789
#>   <https://doi.org/10.1093/bioinformatics/btu789>.
#> 
#> Caldeweyher E, Ehlert S, Hansen A, Neugebauer H, Spicher S, Bannwarth
#> C, Grimme S (2019). "A generally applicable atomic-charge dependent
#> London dispersion correction." _The Journal of Chemical Physics_,
#> *150*, 154122. doi:10.1063/1.5090222
#> <https://doi.org/10.1063/1.5090222>.
#> 
#> Maier J, Martinez C, Kasavajhala K, Wickstrom L, Hauser K, Simmerling C
#> (2015). "ff14SB: improving the accuracy of protein side chain and
#> backbone parameters from ff99SB." _Journal of Chemical Theory and
#> Computation_, *11*, 3696-3713. doi:10.1021/acs.jctc.5b00255
#> <https://doi.org/10.1021/acs.jctc.5b00255>.
#> 
#> Eastman P, others (2024). "OpenMM 8: molecular dynamics simulation with
#> machine learning potentials." _The Journal of Physical Chemistry B_,
#> *128*, 109-116. doi:10.1021/acs.jpcb.3c06662
#> <https://doi.org/10.1021/acs.jpcb.3c06662>.
#> 
#> To see these entries in BibTeX format, use 'print(<citation>,
#> bibtex=TRUE)', 'toBibtex(.)', or set
#> 'options(citation.bibtex.max=999)'.
```

## Authors

Aki Havulinna <aki.havulinna@utu.fi> (maintainer, author).

Use of AI: This package was co-created with Claude Science.
