# Fragments of a binding site

`site_fragments()` returns the ligand and each residue of a
[`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
result as separate molecules, each capped with hydrogens where it was
bonded to the rest of the site (the residues of a chain segment are
separated), with the hydrogens of the site. They are used for
[`interaction_energies()`](https://akihav-utu.github.io/Ouroboros/reference/interaction_energies.md).

## Usage

``` r
site_fragments(site)
```

## Arguments

- site:

  A
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  result.

## Value

A named list of `ouroboros_molecule`s (`"ligand"`, then e.g.
`"ASN23:A"`), each with attribute `charge`.
