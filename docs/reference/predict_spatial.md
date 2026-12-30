# Spatial Out-of-Sample Prediction (Kriging / Spatial Interpolation)

Predicts linear predictors or expected responses at new coordinates (and
optionally new time points) using the fitted spatial basis and
coefficients.

## Usage

``` r
predict_spatial(
  object,
  new_X = NULL,
  new_coords = NULL,
  new_time = NULL,
  new_offset = NULL,
  type = c("response", "link")
)
```

## Arguments

- object:

  Fitted continuous \`"autoSpatial"\` model (\`"bspline"\`,
  \`"matern"\`, or \`"none"\`).

- new_X:

  Optional fixed-effect matrix for new locations.

- new_coords:

  Optional \\N\_{\text{new}} \times 2\\ coordinates.

- new_time:

  Optional time vector for spatiotemporal models.

- new_offset:

  Optional offset vector/matrix.

- type:

  \`"response"\` (default) or \`"link"\`.

## Value

Numeric vector (univariate) or matrix (multivariate) of predictions.
