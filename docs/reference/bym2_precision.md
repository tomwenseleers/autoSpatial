# Construct Riebler-Scaled BYM2 Areal Eigen-Basis from an Adjacency Matrix

Computes the exact scaled Besag ICAR graph Laplacian \\Q\_\* =
(\mathrm{diag}(W \mathbf{1}) - W) / s\\ following Riebler et al. (2016),
where \\s\\ is the geometric mean of the marginal variances on the
non-null connected-component eigenspace so that the structured spatial
effect \\\mathbf{u} \sim \mathcal{N}(\mathbf{0}, Q\_\*^+)\\ has unit
geometric-mean marginal variance. Returns the orthonormal non-null
eigenvectors \`B\` and scaled eigenvalues \`pen_d\` that diagonalise the
exact BYM2 prior covariance \\\sigma^2 (\phi Q\_\*^+ + (1 - \phi)
I_N)\\.

## Usage

``` r
bym2_precision(W, tol = 1e-08)
```

## Arguments

- W:

  Symmetric \\N \times N\\ adjacency matrix (0/1 or nonnegative weights,
  e.g., from \`spdep::nb2mat(..., style = "B")\`).

- tol:

  Eigenvalue threshold for identifying connected-component null vectors
  (default \`1e-8\`).

## Value

A list of class \`"autoSpatial_basis"\` with \`B\`, \`pen_d\`,
\`scale\`, \`n_components\`, and \`type = "bym2"\`.
