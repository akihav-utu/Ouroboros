# Show a binding site in a protein

Adds the residues of a
[`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
result to a widget from
[`NGLVieweR_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md):
their side chains as sticks, residue labels, and NGL's contacts between
ligand and residues (hydrogen bonds, ionic interactions, cation-pi and
pi-stacking; NGL infers them from the heavy atoms), and zooms to the
site.

## Usage

``` r
addBindingSite(
  NGLVieweR,
  site,
  representation = "licorice",
  labels = TRUE,
  contacts = TRUE,
  focus = TRUE,
  param = list(),
  values = NULL,
  palette = c("#2166AC", "white", "#B2182B"),
  limits = NULL
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget showing the structure of the site.

- site:

  A
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  result.

- representation:

  NGL representation of the residues.

- labels:

  Label the residues.

- contacts:

  Show NGL contacts between ligand and residues.

- focus:

  Zoom to the site.

- param:

  Further NGL parameters of the residue representation.

- values:

  Colour each residue by a value instead of by element: an
  [`interaction_energies()`](https://akihav-utu.github.io/Ouroboros/reference/interaction_energies.md)
  result (its `e_int`), or a numeric vector named like the residues
  (`"ASP128:A"`). Residues without a value are grey.

- palette:

  Colours from the lower to the upper limit (default blue, attractive,
  to red, repulsive).

- limits:

  Values at the ends of the palette; default symmetric about zero.

## Value

The widget.
