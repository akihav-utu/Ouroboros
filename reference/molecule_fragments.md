# Fragments of a molecule

Splits a molecule into its covalently bonded fragments (connected
components of the bond graph), e.g. the two bases of a base pair or the
molecules of a cluster.

## Usage

``` r
molecule_fragments(x)
```

## Arguments

- x:

  A molecule; bonds are guessed when missing.

## Value

A list of atom-index vectors (1-based), ordered by their first atom.
