# Show and save protein structures

`NGLVieweR_structure()` starts an NGLVieweR widget from an
`ouroboros_structure`
([`uniprot_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)),
a file path, or file text. `read_structure()` reads a local PDB or mmCIF
file (or text) into an `ouroboros_structure`; AlphaFold DB files (an
`AF-` file name or an AlphaFold header) are recognised, and for PDB
format the mean pLDDT is taken from the CA atoms. AlphaFold models are
coloured by pLDDT (orange \< 50, yellow 50-70, light blue 70-90, dark
blue \> 90, the AlphaFold DB colours); other structures by chain.
Ligands are shown as ball-and-stick. `write_structure()` writes the
file.

## Usage

``` r
NGLVieweR_structure(
  x,
  representation = "cartoon",
  color = NULL,
  ligands = TRUE,
  param = list(),
  format = NULL,
  width = NULL,
  height = NULL,
  elementId = NULL,
  material = "default",
  orient = TRUE,
  view = getOption("Ouroboros.view", "three-quarter"),
  tilt = "auto",
  fill = getOption("Ouroboros.fill", 0.9)
)

read_structure(file, format = NULL)

write_structure(x, file)
```

## Arguments

- x:

  An `ouroboros_structure`, or a file path or text (with `format`).

- representation:

  NGL representation of the polymer, e.g. `"cartoon"`, `"backbone"`,
  `"surface"`, `"licorice"`; `NULL` loads the structure without
  representations (e.g. under
  [`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md)).

- color:

  NGL colour scheme (e.g. `"chainname"`, `"sstruc"`, `"residueindex"`,
  `"bfactor"`, `"hydrophobicity"`), `"plddt"`, a colour name or hex
  code, or `NULL` for the default above.

- ligands:

  Show ligands (NGL selection `"ligand"`) as ball-and-stick.

- param:

  Further NGL parameters of the representation.

- format:

  File format for path or text input (`"pdb"`, `"cif"`); by default from
  the file extension, or guessed from the text.

- width, height, elementId:

  Passed to
  [`NGLVieweR::NGLVieweR()`](https://rdrr.io/pkg/NGLVieweR/man/NGLVieweR.html).

- material:

  Material preset of the polymer representation, see
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)
  (e.g. `"glass"`, `"glossy"`), or a list of NGL parameters; `param`
  overrides it.

- orient, view, tilt, fill:

  Starting orientation and zoom, as in
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)
  (three-quarter view from the principal axes of the atoms, filling 90 %
  of the viewer); `orient = FALSE` keeps the coordinate axes.

- file:

  Output path.

## Value

`NGLVieweR_structure()`: an NGLVieweR widget. `read_structure()`: an
`ouroboros_structure`. `write_structure()`: `file`, invisibly.
