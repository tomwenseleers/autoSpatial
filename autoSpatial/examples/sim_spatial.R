# 1. BYM2 areal Poisson disease-mapping benchmark with spatial confounding
sim_bym <- sim_spatial(
  N = 100L, S = 1L, family = "poisson", spatial_type = "bym2",
  beta_true = 0.55, confound = 0.65, sigma_spatial = 0.70, phi_bym2 = 0.80,
  seed = 1L
)
cat(sprintf("BYM2 grid: N = %d | Confounding cor(x1, f_true) = %.2f\n",
            length(sim_bym$Y), cor(sim_bym$X[, 1], sim_bym$f_true)))

# 2. Continuous spatial ecology Negative Binomial benchmark
sim_nb <- sim_spatial(
  N = 150L, S = 1L, family = "nb", spatial_type = "continuous",
  beta_true = 0.60, confound = 0.50, disp = 2.5, seed = 2L
)
summary(sim_nb$Y)

# 3. Multivariate Visium-style ZINB spatial transcriptomics cohort (K = 2 factors)
sim_st <- sim_spatial(
  N = 160L, S = 12L, K_true = 2L, family = "zinb",
  sigma_spatial = 0.85, pi0 = 0.25, seed = 3L
)
cat(sprintf("ZINB matrix: %dx%d | Empirical zero fraction: %.1f%%\n",
            nrow(sim_st$Y), ncol(sim_st$Y), 100 * mean(sim_st$Y == 0)))
