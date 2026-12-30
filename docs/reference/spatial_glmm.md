# Fast Univariate & Multivariate Spatiotemporal and BYM2 Areal GLMMs

Fits univariate or multivariate spatial and spatiotemporal Generalised
Linear Mixed Models across Gaussian, Binomial, Poisson, Negative
Binomial (\`"nb"\`), Zero-Inflated Negative Binomial (\`"zinb"\`), and
Gamma outcomes with optional exposure offsets and native missing values
(\`NA\`). Automatically dispatches:

- \*\*Areal Disease Mapping (\`W\` supplied or \`spatial_type =
  "bym2"\`):\*\* Exact Riebler-scaled BYM2 spectral Laplace-REML jointly
  estimating total spatial variance \\\sigma^2\\ and spatial mixing
  proportion \\\phi \in (0, 1)\\ with exact REML curvature standard
  errors.

- \*\*Continuous 2-D/3-D Univariate Spatial GLMMs:\*\* Penalised
  B-spline or Matern-3/2 basis with Fellner-Schall Wood REML smoothness
  selection, exact spatial-confounding Schur-complement covariances, and
  spatial-block Huber-White sandwich SEs.

- \*\*High-Dimensional Multivariate Spatial Factor Models (\`ncol(Y) \>
  1\`):\*\* Column-major OpenMP alternating Fisher-Newton across \\S\\
  responses (e.g., 10,000 Visium spots x 100 ZINB genes) with
  single-pass Fisher-calibrated automatic spatial factor rank selection
  (\`n_factors = "auto"\`) and per-factor Fellner-Schall REML
  smoothness.

## Usage

``` r
spatial_glmm(
  Y,
  X = NULL,
  coords = NULL,
  W = NULL,
  time = NULL,
  offset = NULL,
  family = c("gaussian", "binomial", "poisson", "nb", "zinb", "gamma"),
  spatial_type = c("auto", "bym2", "bspline", "matern", "none"),
  n_knots = 6L,
  n_factors = "auto",
  max_factors = 10L,
  rank_mult = 1.48,
  block_id = NULL,
  n_blocks = 12L,
  lam_init = 1,
  max_outer = 20L,
  ncores = 1L,
  data = NULL
)
```

## Arguments

- Y:

  Numeric vector (univariate, length \\N\\) or \\N \times S\\ response
  matrix (\`NA\` entries natively supported).

- X:

  Optional \\N \times P\\ fixed-effect design matrix (an intercept
  column is automatically prepended if absent).

- coords:

  Optional \\N \times 2\\ spatial coordinate matrix for continuous
  spatial/spatiotemporal models.

- W:

  Optional \\N \times N\\ symmetric areal adjacency matrix (e.g., from
  \`spdep::nb2mat(..., style = "B")\`) for exact BYM2 areal models.

- time:

  Optional numeric vector of length \\N\\ for 3-D spatiotemporal
  modelling.

- offset:

  Optional numeric vector (length \\N\\) or \\N \times S\\ matrix of
  log-exposure / library-size offsets (default \`NULL\` -\> zeros).

- family:

  Response distribution: \`"gaussian"\`, \`"binomial"\`, \`"poisson"\`,
  \`"nb"\`, \`"zinb"\`, or \`"gamma"\`.

- spatial_type:

  \`"auto"\` (selects \`"bym2"\` when \`W\` is supplied, else
  \`"bspline"\`), \`"bym2"\`, \`"bspline"\`, \`"matern"\`, or
  \`"none"\`.

- n_knots:

  Number of 1-D knots per spatial dimension (default \`6L\`).

- n_factors:

  For multivariate \`Y\`: \`"auto"\` (default, Gavish-Donoho threshold
  on spatially projected Fisher score residuals) or non-negative integer
  \\K\\.

- max_factors:

  Maximum spatial factors when \`n_factors = "auto"\` (default \`10L\`).

- rank_mult:

  Multiplier on the random-matrix noise edge for automatic spatial rank
  selection (default \`1.48\`).

- block_id:

  Optional integer vector of geographic block IDs for spatial-block
  Huber-White sandwich covariance estimation.

- n_blocks:

  Number of automatic spatial blocks if \`block_id\` is \`NULL\`
  (default \`12L\`).

- lam_init:

  Initial smoothness penalty (default \`1.0\`).

- max_outer:

  Maximum outer REML / alternating iterations (default \`20L\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

An object of class \`"autoSpatial"\`.
