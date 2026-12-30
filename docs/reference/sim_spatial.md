# Simulate Confounded Continuous, BYM2 Areal, or Multivariate Spatial Data

Generates spatial benchmarks with optional spatial confounding between
covariates and latent spatial fields, supporting univariate continuous
fields, exact Riebler-scaled BYM2 areal maps, and high-dimensional
Visium-style ZINB spatial transcriptomics.

## Usage

``` r
sim_spatial(
  N = 400L,
  S = 1L,
  K_true = 3L,
  family = c("gaussian", "binomial", "poisson", "nb", "zinb", "gamma"),
  spatial_type = c("continuous", "bym2"),
  W = NULL,
  beta_true = 0.6,
  confound = 0.6,
  sigma_spatial = 0.8,
  phi_bym2 = 0.75,
  disp = 2,
  pi0 = 0.25,
  seed = 42L
)
```

## Arguments

- N:

  Number of sites/spots (for \`"bym2"\`, must be a square grid if \`W\`
  is not supplied, default \`400L\`).

- S:

  Number of responses (\`1L\` for univariate, \`\>1L\` for multivariate
  spatial factor simulation).

- K_true:

  True number of spatial factors (for \`S \> 1L\`, default \`3L\`).

- family:

  Response family: \`"gaussian"\`, \`"binomial"\`, \`"poisson"\`,
  \`"nb"\`, \`"zinb"\`, or \`"gamma"\`.

- spatial_type:

  \`"continuous"\` (default) or \`"bym2"\`.

- W:

  Optional adjacency matrix for \`"bym2"\`; if \`NULL\`, constructs a
  queen-rook grid of size \\\lfloor\sqrt{N}\rfloor \times
  \lfloor\sqrt{N}\rfloor\\.

- beta_true:

  Numeric true covariate slope (default \`0.6\`).

- confound:

  Strength of spatial confounding correlating covariate \`x\` with the
  latent spatial field (default \`0.6\`).

- sigma_spatial:

  Spatial field SD (default \`0.8\`).

- phi_bym2:

  True BYM2 structured mixing proportion \\\phi \in (0, 1)\\ (default
  \`0.75\`).

- disp:

  Dispersion parameter (\`sigma^2\` for Gaussian, \`theta\` for NB/ZINB,
  shape for Gamma; default \`2.0\`).

- pi0:

  Zero-inflation probability for \`"zinb"\` (default \`0.25\`).

- seed:

  Random seed (default \`42L\`).

## Value

A list with \`Y\`, \`X\`, \`coords\`, \`W\`, \`offset\`, \`f_true\`,
\`beta_true\`, and \`truth\`.
