# The history of Ouroboros

Ouroboros finally makes real a dream I had almost 25 years ago.

In 2002, as a chemical engineer, I kept thinking of August Kekulé’s
dream of the Ouroboros, the snake biting its own tail, which led him to
see benzene as a ring molecule.

![Kekulé dozing by the fire, with a ring of snakes around a benzene
molecule above him](history/kekule_dream.jpg)

Kekulé’s dream of the snake biting its tail (illustration generated with
Google Gemini).

Textbooks said that the delocalised π-orbital clouds give benzene its
unusual aromatic stability. But I could not find good pictures of what
those orbital clouds look like. My dream was to create such a picture.

At that time I got quite close. I built sp² hybrid orbitals from
“hydrogen” s and p orbitals, and used the linear combination of atomic
orbitals (LCAO) to form the delocalised π orbitals from the remaining p
orbitals. All the coefficients were found by trial and error, but the
molecular geometry was correct.

I created the surfaces as vector graphics in MATLAB with its
`isosurface` function and rendered them with POV-Ray. Below are the
actual images from 2002.

![Three sp2 hybrid orbitals and a p orbital of carbon, rendered as red
and blue glass](history/sp2_2002.png)

sp² hybrid orbitals and free p-orbitals of carbon (2002).

![The orbital clouds of benzene, rendered as red and blue
glass](history/benz_2002.png)

The orbital clouds of benzene (2002).

Life led to other things, but I always wanted to return to this and do
it properly. Hence I finally created RPySCF and Ouroboros, which do
this, and much more.

The same idea today: the fully delocalised π orbital (a_(2u)) of benzene
from a Hartree-Fock calculation (RHF/6-31G\*) with RPySCF, drawn by
Ouroboros in the Kartio glass theme (`theme = "cobalt_ruby"`).

How to move the picture:

| Mouse or key                 | Action                            |
|------------------------------|-----------------------------------|
| left drag                    | rotate freely                     |
| Alt (Option) + left drag     | rotate about one axis only        |
| right drag                   | turn in the plane of the screen   |
| scroll, or Shift + left drag | zoom                              |
| Ctrl + left drag             | move                              |
| `r`                          | return to the original view       |
| `i` / `k`                    | spin / rock (press again to stop) |

The keys work after you click the picture once.

The code of this picture

``` r

library(Ouroboros)
library(RPySCF)

# Benzene in an ideal D6h geometry (C-C 1.39 A, C-H 1.09 A)
a <- (0:5) * pi / 3
bz <- molecule(rep(c("C", "H"), each = 6),
               x = c(1.39 * cos(a), 2.48 * cos(a)),
               y = c(1.39 * sin(a), 2.48 * sin(a)),
               z = 0, title = "benzene")
mol <- gto_M(atom = as_atom(bz), basis = "6-31g*", symmetry = TRUE, verbose = 0)
mf <- scf_RHF(mol)
invisible(mf$kernel())

# The fully delocalised pi orbital: a2u in D6h, B1u in PySCF's subgroup D2h.
# On the ring axis the orbital is at most 0.047, so a surface above that
# opens a hole in the middle of each lobe: two rings above and below the plane.
symm <- pyscf_import("symm")
irrep <- as.vector(symm$label_orb_symm(mol, mol$irrep_name, mol$symm_orb, mf$mo_coeff))
occupied <- which(mf$mo_occ > 0)
pi_orbital <- occupied[irrep[occupied] == "B1u"][1]

# As in the 2002 picture: the ring turned 30 degrees about its own axis,
# then turned over so that the red lobe is on top. rotate takes turns about
# the screen x, y and z axes (in that order); these three give that result.
NGLVieweR_mole(mf, tilt = 57, rotate = c(176.1, -24.8, -17.5), fill = 1,
               width = "100%", height = "480px") |>
  addOrbital(mf, pi_orbital, isolevel = 0.055, theme = "cobalt_ruby") |>
  NGLVieweR::stageParameters(backgroundColor = "white")
```
