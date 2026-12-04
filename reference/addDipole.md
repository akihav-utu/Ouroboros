# Add a dipole-moment arrow

Draws the electric dipole moment as an arrow (a cylinder with a cone
head) in the physics convention: it points from the negative towards the
positive end of the molecule. For a PySCF result the dipole moment is
taken from `mf$dip_moment(unit = "Debye")` and the arrow starts at the
centre of mass; a dipole vector can also be given directly with
`origin`.

## Usage

``` r
addDipole(
  NGLVieweR,
  x,
  origin = NULL,
  scale = 0.6,
  color = "#e66101",
  radius = 0.05,
  head_radius = 0.14,
  head_length = 0.3,
  label = TRUE,
  name = "dipole"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- x:

  A converged PySCF mean-field object, or a dipole vector `c(x, y, z)`
  in Debye.

- origin:

  Start of the arrow (Angstrom). Default: the centre of mass of `x$mol`;
  required when `x` is a vector.

- scale:

  Arrow length per Debye (Angstrom).

- color:

  Arrow colour.

- radius, head_radius, head_length:

  Shaft radius, head radius and head length (Angstrom).

- label:

  Label the arrow tip with the magnitude (`TRUE`), a text of your own,
  or `FALSE` for none.

- name:

  Name of the shape component.

## Value

The widget; `attr(widget, "dipole")` is the dipole vector (Debye).

## See also

[`addShape()`](https://akihav-utu.github.io/Ouroboros/reference/addShape.md),
[`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md).

## Examples

``` r
w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                             c(0.1173, -0.4692, -0.4692)))
w <- addDipole(w, c(0, 0, -1.98), origin = c(0, 0, 0.065))
if (FALSE) { # \dontrun{
library(RPySCF)
mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
             basis = "aug-cc-pVDZ", verbose = 0)
mf <- scf_RHF(mol)
mf$kernel()
NGLVieweR_mole(mf) |> addAtomValues(atomic_charges(mf)) |> addDipole(mf)
} # }
```
