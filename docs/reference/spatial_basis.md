# Build Orthogonalised Continuous 2-D/3-D Spatial or Spatiotemporal Basis

Constructs a centred, roughness-orthogonalised spatial or spatiotemporal
basis matrix \\B \in \mathbb{R}^{N \times M_b}\\ with diagonal penalty
weights \`pen_d\`, supporting tensor-product cubic B-splines
(\`"bspline"\`) and radial Matern-3/2 thin-plate bases (\`"matern"\`).

## Usage

``` r
spatial_basis(
  coords,
  n_knots = 6L,
  time = NULL,
  n_time_knots = 4L,
  type = c("bspline", "matern"),
  max_basis = 80L
)
```

## Arguments

- coords:

  Numeric \\N \times 2\\ matrix (or \`data.frame\`) of spatial
  coordinates \`(x, y)\`.

- n_knots:

  Number of 1-D knots per spatial dimension for \`"bspline"\` (default
  \`6L\`, yielding up to \`n_knots^2 - 1\` centred basis functions), or
  total number of radial Matern knots when \`type = "matern"\` (default
  \`min(49L, n_knots^2)\`).

- time:

  Optional numeric vector of length \`N\` for 3-D spatiotemporal
  modelling.

- n_time_knots:

  Number of 1-D B-spline knots for time (default \`4L\`).

- type:

  \`"bspline"\` (default) or \`"matern"\`.

- max_basis:

  Maximum number of retained basis columns (default \`80L\`).

## Value

An object of class \`"autoSpatial_basis"\` containing \`B\`, \`pen_d\`,
and basis metadata for exact out-of-sample evaluation via
\[predict_spatial()\].
