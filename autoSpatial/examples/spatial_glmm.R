# 1. BYM2 areal disease mapping across 100 contiguous health districts
#    with population log-expected-count offsets and spatially confounded deprivation
set.seed(10L)
sim_bym <- sim_spatial(
  N = 100L, S = 1L, family = "poisson", spatial_type = "bym2",
  beta_true = 0.55, confound = 0.60, sigma_spatial = 0.70, phi_bym2 = 0.75,
  seed = 10L
)
expected_cases <- runif(nrow(sim_bym$W), 8, 25)
obs_cases <- rpois(nrow(sim_bym$W),
                   expected_cases * exp(-0.2 + 0.55 * sim_bym$X[, 1] + sim_bym$f_true))
colnames(sim_bym$X) <- "deprivation"

fit_bym <- spatial_glmm(
  Y = obs_cases, X = sim_bym$X, W = sim_bym$W, offset = log(expected_cases),
  family = "poisson", spatial_type = "bym2", ncores = 1L
)
summary(fit_bym)

# 2. Continuous 2-D spatial ecology NB2 GLMM via formula interface
set.seed(20L)
sim_eco <- sim_spatial(
  N = 160L, S = 1L, family = "nb", spatial_type = "continuous",
  beta_true = 0.65, confound = 0.50, sigma_spatial = 0.75, disp = 3.0, seed = 20L
)
df_eco <- data.frame(
  counts = sim_eco$Y,
  canopy = sim_eco$X[, 1],
  habitat = factor(rep(c("riparian", "upland"), length.out = 160L))
)
fit_eco <- spatial_glmm(
  counts ~ canopy + habitat, data = df_eco, coords = sim_eco$coords,
  family = "nb", spatial_type = "bspline", n_knots = 5L, ncores = 1L
)
coef(fit_eco)

# 3. Multivariate Visium-style ZINB spatial transcriptomics with automatic rank selection
sim_st <- sim_spatial(
  N = 180L, S = 12L, K_true = 2L, family = "zinb",
  sigma_spatial = 0.90, pi0 = 0.20, seed = 31L
)
fit_st <- spatial_glmm(
  Y = sim_st$Y, X = sim_st$X, coords = sim_st$coords,
  family = "zinb", n_knots = 5L, n_factors = "auto", ncores = 1L
)
fit_st
