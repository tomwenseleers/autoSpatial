# Compare spatial-block sandwich vs. Schur-complement observed Fisher 95% CIs
# in a spatially confounded BYM2 areal disease-mapping study
sim <- sim_spatial(
  N = 100L, S = 1L, family = "poisson", spatial_type = "bym2",
  beta_true = 0.55, confound = 0.65, sigma_spatial = 0.70, phi_bym2 = 0.75,
  seed = 42L
)
colnames(sim$X) <- "deprivation"

fit <- spatial_glmm(
  sim$Y, sim$X, W = sim$W, family = "poisson", spatial_type = "bym2", ncores = 1L
)

# 1. Spatial-block Huber-White sandwich CIs + BYM2 sigma & phi REML curvature CIs
ci_sand <- confint(fit, se_type = "sandwich", include_bym2 = TRUE, level = 0.95)
ci_sand

# 2. Exact spatial-confounding Schur-complement observed Fisher CIs for fixed terms
ci_obs <- confint(fit, parm = c("(Intercept)", "deprivation"),
                  se_type = "observed", include_bym2 = FALSE)
ci_obs
