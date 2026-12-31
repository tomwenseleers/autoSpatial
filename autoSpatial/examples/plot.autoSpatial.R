# Spatial field and multivariate spatial-factor map visualization
# 1. Univariate ecological spatial abundance field
sim_uni <- sim_spatial(
  N = 160L, S = 1L, family = "nb", spatial_type = "continuous",
  beta_true = 0.55, confound = 0.45, sigma_spatial = 0.80, seed = 81L
)
fit_uni <- spatial_glmm(
  sim_uni$Y, sim_uni$X, coords = sim_uni$coords,
  family = "nb", spatial_type = "bspline", n_knots = 5L, ncores = 1L
)

# 2. Multivariate Visium-style spatial factor model (2 spatial expression domains)
sim_mv <- sim_spatial(
  N = 180L, S = 12L, K_true = 2L, family = "nb",
  sigma_spatial = 0.90, seed = 82L
)
fit_mv <- spatial_glmm(
  sim_mv$Y, sim_mv$X, coords = sim_mv$coords,
  family = "nb", n_knots = 5L, n_factors = 2L, ncores = 1L
)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  p_uni <- plot(fit_uni, coords = sim_uni$coords)
  print(p_uni)

  p_sf1 <- plot(fit_mv, coords = sim_mv$coords, factor = 1L)
  print(p_sf1)
}
