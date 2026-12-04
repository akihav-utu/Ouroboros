# Infrared intensities and Raman activities of normal modes

Computes, for every harmonic normal mode, the infrared intensity and the
Raman activity from the derivatives of the dipole moment and of the
static polarisability along the normal coordinate. The derivatives are
central differences: the geometry is displaced by `+-step` along each
mass-weighted normal coordinate Q, and at each displaced geometry the
SCF is converged (starting from the density at the reference geometry)
and the polarisability solved from the coupled-perturbed equations (CPHF
for HF, CPKS for DFT, through `mf$gen_response()`). That is two SCF and
two CPHF solutions per mode. Needs 'RPySCF'.

## Usage

``` r
vibrational_intensities(
  mf,
  modes = NULL,
  which = NULL,
  step = 0.01,
  raman = TRUE,
  conv_tol = 1e-11,
  cphf_tol = 1e-08,
  verbose = FALSE
)
```

## Arguments

- mf:

  A converged closed-shell PySCF mean-field object (RHF or RKS) at the
  geometry of the harmonic analysis.

- modes:

  A
  [`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
  result for `mf`; computed (with the analytic Hessian) if `NULL`.

- which:

  Indices of the modes to compute (default all).

- step:

  Displacement along Q in Angstrom amu^(1/2). 0.01 moves a hydrogen atom
  by about 0.01 Angstrom.

- raman:

  Also compute the polarisability derivatives (the Raman activities);
  `FALSE` halves the cost.

- conv_tol:

  SCF convergence threshold at the displaced geometries.

- cphf_tol:

  Convergence threshold of the CPHF equations.

- verbose:

  Print the progress per mode.

## Value

A data frame of class `vib_intensities` with `mode`, `wavenumber`
(cm^-1), `ir_intensity` (km/mol), and with `raman = TRUE`
`raman_activity` (Angstrom^4/amu) and `depolarization`; with the
attributes `dipole_derivative` (`[mode, xyz]`, e amu^(-1/2)),
`polarizability_derivative` (`[mode, 3, 3]`, Angstrom^2 amu^(-1/2)) and
`step`.

## Details

With the normal coordinate Q in units of length times amu^(1/2):

- infrared intensity \\A = N_A / (12 \epsilon_0 c^2) \|d\mu/dQ\|^2\\, in
  km/mol (one unit e^2/amu of \\\|d\mu/dQ\|^2\\ is 974.9 km/mol);

- Raman activity \\S = 45 a'^2 + 7 \gamma'^2\\ in Angstrom^4/amu, with
  the mean \\a'\\ and the anisotropy \\\gamma'\\ of the polarisability
  derivative;

- depolarisation ratio (plane-polarised light) \\\rho = 3 \gamma'^2 /
  (45 a'^2 + 4 \gamma'^2)\\, 3/4 for modes that are not totally
  symmetric.

Modes forbidden by symmetry come out at numerical zero (about 1e-5 or
less), which is a check of the calculation rather than an input. For a
degenerate set, the intensity of the set is the sum over its members.

## See also

[`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md),
[`vib_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/vib_spectrum.md),
[`normal_mode_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_gallery.md).

## Examples

``` r
if (FALSE) { # \dontrun{
mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                     basis = "6-31g*", verbose = 0L)
mf <- RPySCF::scf_RHF(mol)
mf$kernel()
modes <- harmonic_analysis(mf)
vibrational_intensities(mf, modes)
} # }
```
