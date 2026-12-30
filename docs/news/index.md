# Changelog

## autoSpatial 0.2.0

- Initial release of `autoSpatial`: compiled C++17 OpenMP univariate and
  multivariate spatial/spatiotemporal GLMMs across Gaussian, Binomial,
  Poisson, NB2, ZINB, and Gamma outcomes, unifying exact Riebler-scaled
  BYM2 areal disease mapping
  ([`bym2_precision()`](https://tomwenseleers.github.io/autoSpatial/reference/bym2_precision.md) +
  exact 2-D Laplace REML over ), continuous 2-D/3-D B-spline and Matern
  basis fields with Fellner-Schall Wood REML, and high-dimensional
  Visium-scale multivariate spatial factor models with single-pass
  Fisher-calibrated automatic rank selection, spatial-confounding
  Schur-complement and block sandwich CIs, and geographically disjoint
  Universal Inference
  ([`validate_spatial()`](https://tomwenseleers.github.io/autoSpatial/reference/validate_spatial.md)).
