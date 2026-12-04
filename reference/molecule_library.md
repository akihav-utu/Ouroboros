# Molecule libraries

A molecule library is a multi-record SDF file in which every record
carries data fields that describe the molecule. Ouroboros comes with two
libraries, optimised at the B3LYP/6-31G\* level (HI: def2-SVP with its
effective core potential) and symmetrised to their point groups
(`tools/make_molecule_library.R` in the package sources):

## Usage

``` r
molecule_library(file = NULL)

library_molecule(name, library = NULL)

library_mole(name, library = NULL, basis = "sto-3g", ...)

write_molecule_library(
  x,
  file = NULL,
  category = NULL,
  caption = NULL,
  description = NULL,
  point_group = NULL,
  charge = NULL,
  spin = NULL
)

# S3 method for class 'ouroboros_library'
as.data.frame(x, ...)
```

## Arguments

- file:

  A library file (SDF), or the name of a library that comes with
  Ouroboros, `"molecules"` or `"biomolecules"`. `NULL` for the starter
  library (`"molecules"`).

- name:

  The `NAME` of a molecule, or its title (case is ignored).

- library:

  A library from `molecule_library()`, a file or the name of a library
  that comes with Ouroboros; `NULL` for the starter library.

- basis:

  Basis set, passed to
  [`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html).

- ...:

  For `library_mole()`: further arguments of
  [`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html) (e.g.
  `symmetry = TRUE`, `verbose`). Otherwise unused.

- x:

  For `write_molecule_library()`: a named list of molecules (or an
  `ouroboros_library`); the names become `NAME`. For the methods: an
  `ouroboros_library`.

- category, caption, description, point_group, charge, spin:

  Optional values of these fields for `write_molecule_library()`, one
  per molecule (or one for all); `NULL` keeps the molecules' own values.
  `charge` defaults to the sum of the formal charges and `spin` to 0.

## Value

`molecule_library()`: an `ouroboros_library`, a named list of
`ouroboros_molecule`s whose `properties` attribute holds the fields.
`library_molecule()`: an `ouroboros_molecule`. `library_mole()`: a PySCF
`Mole`. `write_molecule_library()`: the SDF text (invisibly when `file`
is given).
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html): a data
frame.

## Details

- `"molecules"`, the starter library of 40 common molecules: diatomics,
  small polyatomics, hydrocarbons and pi systems, functional groups,
  drugs and dyes, and special cases (SF6, ferrocene, Cr(CO)6).

- `"biomolecules"`: the nucleobases (A, G, C, T, U and hypoxanthine, the
  purines as 9H tautomers) and the 22 genetically encoded amino acids
  (L, neutral forms as in the gas phase), grouped by side chain.

Libraries are written in the V3000 format, whose coordinates have 10
decimals: exact symmetry is kept, so PySCF finds the full point group
(`symmetry = TRUE`). The molecules are oriented in PySCF's symmetry
frame (main axis along z).

- `molecule_library()` reads a library: the starter library, or a file
  of your own.

- `library_molecule()` takes one molecule from a library, and
  `library_mole()` builds a PySCF `Mole` from it with its charge and
  spin.

- `write_molecule_library()` writes molecules as a library, filling in
  the fields it can work out (name, formula, charge, spin).

- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives
  the table of the fields, one row per molecule.

The data fields (all optional except `NAME`, which defaults to the
title):

- `NAME`: the key, e.g. `"benzene"`; `TITLE` is the SDF title line.

- `CATEGORY`, `FORMULA` (Hill order), `PUBCHEM_CID`, `SMILES`.

- `CHARGE` and `SPIN` (PySCF's `2S`, the number of unpaired electrons).

- `POINT_GROUP`: PySCF's name, e.g. `"D6h"`, `"Dooh"` (D∞h), usable as
  `symmetry = ` in
  [`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html).

- `CAPTION` (one line) and `DESCRIPTION` (a few sentences), HTML
  allowed: shown by
  [`NGLVieweR_library()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_library.md).

- `GEOMETRY`: how the coordinates were made; `ENERGY`: the energy at
  that level (Hartree), when known.

Any other fields are kept. Subsetting with `[` keeps the class, e.g.
`lib[c("water", "benzene")]`.

## See also

[`NGLVieweR_library()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_library.md)
for the gallery,
[`read_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md),
[`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
and
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)
for molecules to add.

## Examples

``` r
lib <- molecule_library()
lib
#> <ouroboros_library> 40 molecules in 6 categories
#>                   name    formula atoms point_group                    category
#>               hydrogen         H2     2        Dooh                   diatomics
#>               nitrogen         N2     2        Dooh                   diatomics
#>                 oxygen         O2     2        Dooh                   diatomics
#>        carbon_monoxide         CO     2        Coov                   diatomics
#>      hydrogen_fluoride         FH     2        Coov                   diatomics
#>        lithium_hydride        HLi     2        Coov                   diatomics
#>       lithium_fluoride        FLi     2        Coov                   diatomics
#>        hydrogen_iodide         HI     2        Coov                   diatomics
#>                  water        H2O     3         C2v           small polyatomics
#>                ammonia        H3N     4         C3v           small polyatomics
#>                methane        CH4     5          Td           small polyatomics
#>         carbon_dioxide        CO2     3        Dooh           small polyatomics
#>                  ozone         O3     3         C2v           small polyatomics
#>      boron_trifluoride        BF3     4         D3h           small polyatomics
#>           formaldehyde       CH2O     4         C2v           small polyatomics
#>       hydrogen_cyanide        CHN     3        Coov           small polyatomics
#>      hydrogen_peroxide       H2O2     4          C2           small polyatomics
#>                 ethane       C2H6     8         D3d hydrocarbons and pi systems
#>               ethylene       C2H4     6         D2h hydrocarbons and pi systems
#>              acetylene       C2H2     4        Dooh hydrocarbons and pi systems
#>              butadiene       C4H6    10         C2h hydrocarbons and pi systems
#>                benzene       C6H6    12         D6h hydrocarbons and pi systems
#>            naphthalene      C10H8    18         D2h hydrocarbons and pi systems
#>            cyclohexane      C6H12    18         D3d hydrocarbons and pi systems
#>           cyclopropane       C3H6     9         D3h hydrocarbons and pi systems
#>                toluene       C7H8    15          Cs hydrocarbons and pi systems
#>                  furan      C4H4O     9         C2v hydrocarbons and pi systems
#>               methanol       CH4O     6          Cs           functional groups
#>                ethanol      C2H6O     9          Cs           functional groups
#>            acetic_acid     C2H4O2     8          Cs           functional groups
#>                acetone      C3H6O    10         C2v           functional groups
#>               pyridine      C5H5N    11         C2v           functional groups
#>                 phenol      C6H6O    13          Cs           functional groups
#>                   urea     CH4N2O     8          C2           functional groups
#>               caffeine  C8H10N4O2    24          Cs              drugs and dyes
#>                aspirin     C9H8O4    21          C1              drugs and dyes
#>              isoindigo C16H10N2O2    30          C2              drugs and dyes
#>    sulfur_hexafluoride        F6S     7          Oh               special cases
#>              ferrocene   C10H10Fe    21         D5h               special cases
#>  chromium_hexacarbonyl     C6CrO6    13          Oh               special cases
head(as.data.frame(lib)[, c("name", "formula", "point_group")])
#>                name formula point_group
#> 1          hydrogen      H2        Dooh
#> 2          nitrogen      N2        Dooh
#> 3            oxygen      O2        Dooh
#> 4   carbon_monoxide      CO        Coov
#> 5 hydrogen_fluoride      FH        Coov
#> 6   lithium_hydride     HLi        Coov
benzene <- library_molecule("benzene")
if (FALSE) { # \dontrun{
mol <- library_mole("oxygen", basis = "cc-pvdz")   # spin = 2 from the library
NGLVieweR_library()                               # all molecules in one gallery
NGLVieweR_library("biomolecules")                 # nucleobases and amino acids

# a library of your own
mine <- list(water = library_molecule("water"),
             caffeine = pubchem_molecule("caffeine"))
write_molecule_library(mine, "my_molecules.sdf", category = "examples",
                       caption = c("Water", "Caffeine from PubChem"))
NGLVieweR_library(molecule_library("my_molecules.sdf"))
} # }
```
