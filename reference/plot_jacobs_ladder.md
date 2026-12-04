# Jacob's ladder of density functionals

Draws Perdew's "Jacob's ladder" (2001): five rungs (LDA, GGA, meta-GGA,
hybrid, double hybrid), each a band of the ladder with the ingredient it
adds to the exchange-correlation energy on the left and example
functionals on the right. Functionals named in `colours` are marked with
a dot of their colour and bold text (for example the methods of a page,
in the colours of its other figures); the rest are grey.

## Usage

``` r
plot_jacobs_ladder(
  colours = NULL,
  per_line = 2,
  hf = TRUE,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- colours:

  Named vector of colours; names are functionals as in the diagram
  ("SVWN", "PW92", "PBE", "BLYP", "TPSS", "SCAN", "r2SCAN", "B3LYP",
  "PBE0", "CAM-B3LYP", "wB97X", "B2PLYP", "RPA", "HF"); other names are
  ignored. r2SCAN and wB97X are drawn with a superscript 2 and a Greek
  omega; those spellings are accepted as names too. `NULL` marks none.

- per_line:

  Number of functional names per line in a band.

- hf:

  Show Hartree-Fock (exact exchange alone) in the hybrid band.

- interactive:

  Return an interactive 'plotly' version in which hovering over a
  functional shows its year, PySCF `xc` string and fraction of exact
  exchange; default `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).
Attribute `"size"` gives the width and height (inches) at which the text
sizes and spacing were laid out; use it as the figure size.

## Examples

``` r
p <- plot_jacobs_ladder(c(PBE = "#1f78b4", B3LYP = "#e31a1c"))
attr(p, "size")
#>    width   height 
#> 4.868457 3.600000 
```
