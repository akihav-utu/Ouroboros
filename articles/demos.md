# Demos

The package comes with eight demos. Each one computes its results and
builds an interactive gallery page: one NGL viewer at the top, and below
it a picture of every item. Click a picture to load that item into the
viewer. Then drag to rotate, scroll to zoom, and press **r** to reset
the view.

The pages below were rendered from the demos when this site was built.
They are standalone HTML files that open in a new tab. Some are large
(up to about 20 MB), so they can take a few seconds to load. To run a
demo yourself, use the call shown under it. In an interactive R session
the page opens in the browser, and it is written to R’s temporary
directory ([`tempdir()`](https://rdrr.io/r/base/tempfile.html)). Demos
marked **RPySCF** need [RPySCF](https://github.com/akihav-utu/RPySCF)
and PySCF. The others run on Ouroboros alone.
`demo(package = "Ouroboros")` lists the demos.

- ### Atomic and hybrid orbitals

  Hydrogen-like orbitals from 1s to 3d and from 4f to 5g, evaluated
  analytically on a grid, with surfaces that enclose 90 % of the
  probability. The hybrid sets from sp to sp³d², and sd³, appear both as
  a single hybrid and as the whole set with its polyhedron. No PySCF
  needed.

  `demo("atomic_orbitals", package = "Ouroboros")`

  [s, p and d
  orbitals](https://akihav-utu.github.io/Ouroboros/demos/hydrogen_orbitals_spd.md)
  (10 MB) · [f and g
  orbitals](https://akihav-utu.github.io/Ouroboros/demos/hydrogen_orbitals_fg.md)
  (12 MB) · [hybrid
  orbitals](https://akihav-utu.github.io/Ouroboros/demos/hybrid_orbitals.md)
  (20 MB)

  ### Benzene π orbitals (RPySCF)

  The π orbitals of benzene with exact D6h symmetry (RHF/6-31G\*). PySCF
  works in the subgroup D2h and returns symmetry-adapted orbitals. The
  last picture is the density of the degenerate HOMO pair, which has the
  full sixfold symmetry.

  `demo("benzene_orbitals", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/benzene_orbitals.md)
  (5 MB)

  ### Vibrations of benzene (RPySCF)

  All 30 normal modes of benzene (RHF/6-31G\*) as animations with
  displacement arrows, each with its symmetry species, infrared
  intensity and Raman activity, together with the IR and Raman spectra.

  `demo("benzene_modes", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/benzene_modes.md)
  (6 MB) · [spectra
  (PNG)](https://akihav-utu.github.io/Ouroboros/demos/benzene_spectra.png)
  · [mode table
  (CSV)](https://akihav-utu.github.io/Ouroboros/demos/benzene_modes.csv)

  ### Water orbitals (RPySCF)

  The orbitals of water from HOMO−3 to LUMO+1 (RHF/6-31G\*) as a
  gallery.

  `demo("water_orbital_gallery", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/water_orbital_gallery.md)
  (6 MB)

  ### Orbital surface themes (RPySCF)

  Every surface theme of
  [`surface_themes()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)
  (the colours and materials of the two signs of an orbital) on the HOMO
  and LUMO of formaldehyde (RHF/6-31G\*). The themes include the Kartio
  glass theme `cobalt_ruby`.

  `demo("orbital_themes", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/orbital_themes.md)
  (16 MB)

  ### Colour scales (RPySCF)

  The colour scales of
  [`color_scale()`](https://akihav-utu.github.io/Ouroboros/reference/color_scale.md)
  on the electrostatic potential of water (B3LYP/aug-cc-pVDZ) on the
  0.002 e/Bohr³ density surface.

  `demo("color_scales", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/color_scales.md) (8
  MB)

  ### Viewer controls (RPySCF)

  The viewer controls: rotation locked to an axis, rotation in the
  screen plane and view reset. Shown on formaldehyde and its HOMO
  (RHF/6-31G\*).

  `demo("controls", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/viewer_controls.md)
  (2 MB)

  ### Crystal structures

  Crystals from the Crystallography Open Database: molecular and ionic
  crystals, networks, a metal and doped semiconductors. Each comes with
  its cohesive or lattice energy from periodic DFT. The CIF files are
  bundled with the package, so no network is needed.

  `demo("crystals", package = "Ouroboros")`

  [Open the
  demo](https://akihav-utu.github.io/Ouroboros/demos/crystals.md) (2 MB)
  The pages on this site are made with `tools/build_demo_pages.R` of the
  source repository. It runs each demo in its own R session and copies
  the pages to `docs/demos/`.
