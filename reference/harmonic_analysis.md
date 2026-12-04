# Harmonic vibrational analysis

Wrapper of `pyscf.hessian.thermo.harmonic_analysis`. The Hessian is
computed with `mf$Hessian()$kernel()` unless given. Needs 'RPySCF'.

## Usage

``` r
harmonic_analysis(
  mf,
  hess = NULL,
  exclude_trans = TRUE,
  exclude_rot = TRUE,
  imaginary_freq = FALSE
)
```

## Arguments

- mf:

  A converged PySCF mean-field object (at a stationary point).

- hess:

  Hessian array `[natm, natm, 3, 3]` in atomic units.

- exclude_trans, exclude_rot:

  Remove translations and rotations (PySCF's arguments).

- imaginary_freq:

  PySCF's argument. Ouroboros' default `FALSE` gives imaginary
  frequencies as negative numbers instead of complex numbers.

## Value

A list with PySCF's names, e.g. `freq_wavenumber` (cm^-1), `norm_mode`
(array `[mode, atom, xyz]`), `reduced_mass`, `force_const_dyne`; plus
`mol`.

## See also

[`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md).
