# Confidence Intervals for Spatial Fixed Effects & BYM2 Hyperparameters

Computes 95 Huber-White sandwich SEs (default) or exact
spatial-confounding Schur-complement observed Fisher SEs. For BYM2 areal
models, optionally includes REML curvature intervals for \\\sigma\\ and
spatial mixing \\\phi\\.

## Usage

``` r
# S3 method for class 'autoSpatial'
confint(
  object,
  parm = NULL,
  level = 0.95,
  se_type = c("sandwich", "observed"),
  include_bym2 = TRUE,
  ...
)
```

## Arguments

- object:

  Fitted \`"autoSpatial"\` model.

- parm:

  Optional character vector of covariate names to subset.

- level:

  Confidence level (default \`0.95\`).

- se_type:

  \`"sandwich"\` (default) or \`"observed"\`.

- include_bym2:

  Logical; append BYM2 \`sigma\` and \`phi\` intervals when applicable
  (default \`TRUE\`).

- ...:

  Unused.

## Value

A \`data.frame\` of estimates, SEs, confidence bounds, z-scores, and
p-values.
