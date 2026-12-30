# Geographically Disjoint Universal Inference & Spatial-Block Validation

Validates covariate effects (\`test = "covariates"\`) or spatial field
structure (\`test = "spatial"\`) on strictly disjoint geographic blocks:

- \`null_mode = "val_refit"\` (default): Exact Universal Inference
  split-likelihood-ratio e-value (Wasserman et al., 2020), refitting the
  null model on the held-out validation blocks. Guarantees finite-sample
  Type I error \\\le \alpha\\.

- \`null_mode = "train_refit"\`: Block-clustered paired one-sided test
  of out-of-sample log-likelihood improvement across held-out geographic
  blocks.

## Usage

``` r
validate_spatial(
  fit_train,
  Y_val,
  X_val = NULL,
  coords_val = NULL,
  offset_val = NULL,
  block_val = NULL,
  Y_train = NULL,
  X_train = NULL,
  coords_train = NULL,
  offset_train = NULL,
  fit_null_train = NULL,
  test = c("covariates", "spatial"),
  null_mode = c("val_refit", "train_refit"),
  alpha = 0.05,
  ncores = 1L
)
```

## Arguments

- fit_train:

  Fitted \`"autoSpatial"\` model trained on \`split\$train_idx\`.

- Y_val:

  Validation response vector or matrix.

- X_val:

  Validation fixed-effect matrix (for \`test = "covariates"\` or
  \`"spatial"\`).

- coords_val:

  Optional validation coordinates (for continuous models).

- offset_val:

  Optional validation offsets.

- block_val:

  Optional integer vector of validation block IDs.

- Y_train:

  Optional training response (needed for \`train_refit\` when
  \`fit_null_train\` is not supplied).

- X_train:

  Optional training covariates.

- coords_train:

  Optional training coordinates.

- offset_train:

  Optional training offsets.

- fit_null_train:

  Optional pre-fitted null model on training data.

- test:

  \`"covariates"\` (default, tests \\H_0: \beta\_{\text{non-int}} = 0\\)
  or \`"spatial"\` (tests \\H_0: f(\mathbf{s}) = 0\\).

- null_mode:

  \`"val_refit"\` (exact UI e-value) or \`"train_refit"\`.

- alpha:

  Significance level (default \`0.05\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

A list with \`null_mode\`, \`test\`, \`log_e\`, \`e_value\`,
\`p_value\`, \`confirmed\`, and \`n_val\`.
