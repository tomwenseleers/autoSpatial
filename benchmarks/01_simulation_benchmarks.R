suppressPackageStartupMessages({
  library(autoSpatial)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoSpatial/benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== autoSpatial Benchmark 1: Confounded BYM2, Continuous, ZINB Rank & Block Validation ===\n")

# ---------------------------------------------------------------------------
# Scenario A: BYM2 Areal Spatial Confounding (Poisson, 12x12 = 144 regions, 25 reps)
# ---------------------------------------------------------------------------
cat("\n--- Scenario A: BYM2 Areal Confounding (Poisson, N=144, confound=0.65, 25 reps) ---\n")
n_rep_A <- 25L
beta_A <- 0.55
res_A <- vector("list", n_rep_A)
for (r in seq_len(n_rep_A)) {
  sim <- sim_spatial(N = 144L, S = 1L, family = "poisson", spatial_type = "bym2",
                     beta_true = beta_A, confound = 0.65, sigma_spatial = 0.70,
                     phi_bym2 = 0.75, seed = 100L + r)
  t1 <- proc.time()[["elapsed"]]
  fit <- spatial_glmm(sim$Y, sim$X, W = sim$W, family = "poisson", spatial_type = "bym2",
                      n_blocks = 12L)
  el <- proc.time()[["elapsed"]] - t1
  ci_o <- confint(fit, se_type = "observed", include_bym2 = FALSE)
  ci_s <- confint(fit, se_type = "sandwich", include_bym2 = FALSE)
  ix <- match("x1", ci_o$term)

  # Naive Poisson GLM ignoring spatial structure
  g0 <- glm(sim$Y ~ sim$X[, 1], family = poisson())
  sm0 <- summary(g0)$coefficients
  b0 <- unname(sm0[2, 1]); se0 <- unname(sm0[2, 2])

  res_A[[r]] <- data.frame(
    rep = r, time = el,
    est = ci_o$estimate[ix],
    cov_obs = (ci_o$lower[ix] <= beta_A & beta_A <= ci_o$upper[ix]),
    cov_sand = (ci_s$lower[ix] <= beta_A & beta_A <= ci_s$upper[ix]),
    sigma_hat = fit$bym2$sigma, phi_hat = fit$bym2$phi,
    f_cor = cor(fit$f_hat, sim$f_true),
    naive_est = b0,
    naive_cov = (b0 - 1.96 * se0 <= beta_A & beta_A <= b0 + 1.96 * se0)
  )
}
df_A <- do.call(rbind, res_A)
cat(sprintf("BYM2 Poisson: beta=%.3f (RMSE=%.3f), cov_obs=%.1f%%, cov_sand=%.1f%% | sigma=%.2f (true 0.70), phi=%.2f (true 0.75) | f_cor=%.3f | time=%.2fs\n",
            mean(df_A$est), sqrt(mean((df_A$est - beta_A)^2)),
            100 * mean(df_A$cov_obs), 100 * mean(df_A$cov_sand),
            mean(df_A$sigma_hat), mean(df_A$phi_hat), mean(df_A$f_cor), mean(df_A$time)))
cat(sprintf("Naive Poisson GLM: beta=%.3f (RMSE=%.3f), cov=%.1f%%\n",
            mean(df_A$naive_est), sqrt(mean((df_A$naive_est - beta_A)^2)),
            100 * mean(df_A$naive_cov)))

# ---------------------------------------------------------------------------
# Scenario B: Continuous Spatially Confounded NB2 & ZINB (N=400, 20 reps each)
# ---------------------------------------------------------------------------
cat("\n--- Scenario B: Continuous Confounded NB2 & ZINB (N=400, 20 reps) ---\n")
res_B_list <- list()
for (fam in c("nb", "zinb")) {
  rows <- vector("list", 20L)
  for (r in seq_len(20L)) {
    sim <- sim_spatial(N = 400L, S = 1L, family = fam, spatial_type = "continuous",
                       beta_true = 0.60, confound = 0.65, sigma_spatial = 0.75,
                       disp = 2.0, pi0 = 0.25, seed = 200L + r + (fam == "zinb") * 100L)
    fit <- spatial_glmm(sim$Y, sim$X, coords = sim$coords, family = fam,
                        spatial_type = "bspline", n_knots = 6L, n_blocks = 12L)
    ci_o <- confint(fit, se_type = "observed")
    ci_s <- confint(fit, se_type = "sandwich")
    ix <- match("x1", ci_o$term)
    # Naive non-spatial model
    f0 <- spatial_glmm(sim$Y, sim$X, family = fam, spatial_type = "none")
    c0 <- confint(f0, se_type = "observed")
    ix0 <- match("x1", c0$term)
    rows[[r]] <- data.frame(
      Family = fam, rep = r, est = ci_o$estimate[ix],
      cov_obs = (ci_o$lower[ix] <= 0.60 & 0.60 <= ci_o$upper[ix]),
      cov_sand = (ci_s$lower[ix] <= 0.60 & 0.60 <= ci_s$upper[ix]),
      naive_est = c0$estimate[ix0],
      naive_cov = (c0$lower[ix0] <= 0.60 & 0.60 <= c0$upper[ix0]),
      f_cor = cor(fit$f_hat, sim$f_true), time = fit$elapsed
    )
  }
  df_f <- do.call(rbind, rows)
  res_B_list[[fam]] <- df_f
  cat(sprintf("Continuous %s: beta=%.3f (RMSE=%.3f), cov_obs=%.1f%%, cov_sand=%.1f%% | naive=%.3f (cov=%.1f%%) | f_cor=%.3f\n",
              toupper(fam), mean(df_f$est), sqrt(mean((df_f$est - 0.60)^2)),
              100 * mean(df_f$cov_obs), 100 * mean(df_f$cov_sand),
              mean(df_f$naive_est), 100 * mean(df_f$naive_cov), mean(df_f$f_cor)))
}
df_B <- do.call(rbind, res_B_list)

# ---------------------------------------------------------------------------
# Scenario C: Multivariate ZINB Spatial Rank Recovery (Null K=0 vs Signal K=3)
# ---------------------------------------------------------------------------
cat("\n--- Scenario C: Multivariate ZINB Spatial Rank Recovery (15 Null + 15 Signal) ---\n")
rk_null <- integer(15L); rk_sig <- integer(15L); cc_sig <- numeric(15L)
for (r in seq_len(15L)) {
  s0 <- sim_spatial(N = 350L, S = 25L, K_true = 0L, family = "zinb", pi0 = 0.20, seed = 400L + r)
  f0 <- spatial_glmm(s0$Y, s0$X, coords = s0$coords, family = "zinb", n_knots = 5L, n_factors = "auto", ncores = 4L)
  rk_null[r] <- f0$K_spatial

  s1 <- sim_spatial(N = 350L, S = 25L, K_true = 3L, family = "zinb", sigma_spatial = 0.85, pi0 = 0.20, seed = 500L + r)
  f1 <- spatial_glmm(s1$Y, s1$X, coords = s1$coords, family = "zinb", n_knots = 5L, n_factors = "auto", ncores = 4L)
  rk_sig[r] <- f1$K_spatial
  cc_sig[r] <- if (f1$K_spatial > 0L) mean(cancor(f1$F_spatial, s1$F_true)$cor) else 0.0
}
cat(sprintf("ZINB Rank Recovery: Null exact K=0 in %d/15 (mean=%.2f) | Signal exact K=3 in %d/15 (mean=%.2f, mean CC=%.3f)\n",
            sum(rk_null == 0L), mean(rk_null), sum(rk_sig == 3L), mean(rk_sig), mean(cc_sig)))

# ---------------------------------------------------------------------------
# Scenario D: 100-Replicate Geographically Disjoint Spatial-Block Null Validation
# ---------------------------------------------------------------------------
cat("\n--- Scenario D: 100-Rep Spatial-Block Disjoint Null Validation (beta=0) & Signal Power ---\n")
n_null <- 100L
null_ui <- logical(n_null); null_tr <- logical(n_null)
for (r in seq_len(n_null)) {
  sim0 <- sim_spatial(N = 320L, S = 1L, family = "gaussian", beta_true = 0.0,
                      confound = 0.5, sigma_spatial = 0.8, disp = 0.5, seed = 700L + r)
  sp <- split_spatial_blocks(coords = sim0$coords, n_blocks = 12L, prop_train = 0.5, seed = 800L + r)
  f_tr <- spatial_glmm(sim0$Y[sp$train_idx], sim0$X[sp$train_idx, , drop = FALSE],
                       coords = sim0$coords[sp$train_idx, ], family = "gaussian", n_knots = 5L)
  v_ui <- validate_spatial(f_tr, sim0$Y[sp$val_idx], sim0$X[sp$val_idx, , drop = FALSE],
                           coords_val = sim0$coords[sp$val_idx, ], test = "covariates",
                           null_mode = "val_refit")
  v_tr <- validate_spatial(f_tr, sim0$Y[sp$val_idx], sim0$X[sp$val_idx, , drop = FALSE],
                           coords_val = sim0$coords[sp$val_idx, ], block_val = sp$block_id[sp$val_idx],
                           Y_train = sim0$Y[sp$train_idx], X_train = sim0$X[sp$train_idx, , drop = FALSE],
                           coords_train = sim0$coords[sp$train_idx, ],
                           test = "covariates", null_mode = "train_refit")
  null_ui[r] <- v_ui$confirmed; null_tr[r] <- v_tr$confirmed
}
sig_ui <- logical(30L); sig_tr <- logical(30L)
for (r in seq_len(30L)) {
  sim1 <- sim_spatial(N = 320L, S = 1L, family = "gaussian", beta_true = 0.55,
                      confound = 0.5, sigma_spatial = 0.8, disp = 0.5, seed = 900L + r)
  sp <- split_spatial_blocks(coords = sim1$coords, n_blocks = 12L, prop_train = 0.5, seed = 1000L + r)
  f_tr <- spatial_glmm(sim1$Y[sp$train_idx], sim1$X[sp$train_idx, , drop = FALSE],
                       coords = sim1$coords[sp$train_idx, ], family = "gaussian", n_knots = 5L)
  v_ui <- validate_spatial(f_tr, sim1$Y[sp$val_idx], sim1$X[sp$val_idx, , drop = FALSE],
                           coords_val = sim1$coords[sp$val_idx, ], test = "covariates",
                           null_mode = "val_refit")
  v_tr <- validate_spatial(f_tr, sim1$Y[sp$val_idx], sim1$X[sp$val_idx, , drop = FALSE],
                           coords_val = sim1$coords[sp$val_idx, ], block_val = sp$block_id[sp$val_idx],
                           Y_train = sim1$Y[sp$train_idx], X_train = sim1$X[sp$train_idx, , drop = FALSE],
                           coords_train = sim1$coords[sp$train_idx, ],
                           test = "covariates", null_mode = "train_refit")
  sig_ui[r] <- v_ui$confirmed; sig_tr[r] <- v_tr$confirmed
}
cat(sprintf("100-Rep Null FWER: val_refit (UI) = %d/100 (%.1f%%) | train_refit (block) = %d/100 (%.1f%%)\n",
            sum(null_ui), 100 * mean(null_ui), sum(null_tr), 100 * mean(null_tr)))
cat(sprintf("30-Rep Signal Power: val_refit (UI) = %d/30 (%.1f%%) | train_refit (block) = %d/30 (%.1f%%)\n",
            sum(sig_ui), 100 * mean(sig_ui), sum(sig_tr), 100 * mean(sig_tr)))

saveRDS(list(df_A = df_A, df_B = df_B, rk_null = rk_null, rk_sig = rk_sig, cc_sig = cc_sig,
             null_ui = null_ui, null_tr = null_tr, sig_ui = sig_ui, sig_tr = sig_tr),
        file.path(out_dir, "sim_benchmarks.rds"))

# Figure 1: 3-panel spatial simulation benchmark
df_nb <- df_B[df_B$Family == "nb", ]; df_zi <- df_B[df_B$Family == "zinb", ]
df_cov <- data.frame(
  Setting = factor(c("BYM2\nPoisson\nautoSpatial", "BYM2\nPoisson\nNaive",
                     "Cont.\nNB2\nautoSpatial", "Cont.\nNB2\nNaive",
                     "Cont.\nZINB\nautoSpatial", "Cont.\nZINB\nNaive"),
                   levels = c("BYM2\nPoisson\nautoSpatial", "BYM2\nPoisson\nNaive",
                              "Cont.\nNB2\nautoSpatial", "Cont.\nNB2\nNaive",
                              "Cont.\nZINB\nautoSpatial", "Cont.\nZINB\nNaive")),
  Coverage = c(100 * mean(df_A$cov_obs), 100 * mean(df_A$naive_cov),
               100 * mean(df_nb$cov_obs), 100 * mean(df_nb$naive_cov),
               100 * mean(df_zi$cov_obs), 100 * mean(df_zi$naive_cov)),
  Method = rep(c("autoSpatial", "Naive GLM"), 3L)
)
p1 <- ggplot(df_cov, aes(x = Setting, y = Coverage, fill = Method)) +
  geom_col(width = 0.62, alpha = 0.9) +
  geom_hline(yintercept = 95, linetype = "dashed", colour = "#c0392b", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.0f%%", Coverage)), vjust = -0.35, size = 3.1, fontface = "bold") +
  scale_fill_manual(values = c("autoSpatial" = "#1f618d", "Naive GLM" = "#b0b8bf")) +
  scale_y_continuous(limits = c(0, 110)) +
  labs(title = "A. Confounded Spatial 95% CI Coverage",
       subtitle = "Nominal 95% target under spatial confounding (r = 0.65)",
       x = NULL, y = "Empirical Coverage (%)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

df_rk <- data.frame(
  Regime = factor(c(rep("Null (K = 0)", 15), rep("Signal (K = 3)", 15)),
                  levels = c("Null (K = 0)", "Signal (K = 3)")),
  K_hat = c(rk_null, rk_sig)
)
p2 <- ggplot(df_rk, aes(x = Regime, y = K_hat, fill = Regime)) +
  geom_jitter(width = 0.14, height = 0.05, size = 2.6, shape = 21, colour = "#1b2631") +
  scale_fill_manual(values = c("#5dade2", "#1e8449")) +
  scale_y_continuous(breaks = 0:5, limits = c(-0.3, 4.5)) +
  labs(title = "B. Automatic ZINB Spatial Factor Rank",
       subtitle = sprintf("Null exact %d/15 | Signal exact %d/15 (CC = %.3f)",
                          sum(rk_null == 0L), sum(rk_sig == 3L), mean(cc_sig)),
       x = NULL, y = "Selected Spatial Rank K") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

df_val <- data.frame(
  Mode = factor(c("Null (100 reps)\nval_refit (UI)", "Null (100 reps)\ntrain_refit",
                  "Signal (30 reps)\nval_refit (UI)", "Signal (30 reps)\ntrain_refit"),
                levels = c("Null (100 reps)\nval_refit (UI)", "Null (100 reps)\ntrain_refit",
                           "Signal (30 reps)\nval_refit (UI)", "Signal (30 reps)\ntrain_refit")),
  Rate = c(100 * mean(null_ui), 100 * mean(null_tr), 100 * mean(sig_ui), 100 * mean(sig_tr)),
  Regime = c("Null (FWER)", "Null (FWER)", "Signal (Power)", "Signal (Power)")
)
p3 <- ggplot(df_val, aes(x = Mode, y = Rate, fill = Regime)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "#c0392b", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", Rate)), vjust = -0.35, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Null (FWER)" = "#2e86c1", "Signal (Power)" = "#1e8449")) +
  scale_y_continuous(limits = c(0, 112)) +
  labs(title = "C. Spatial-Block Disjoint Validation",
       subtitle = "5% nominal Type I error across 12 geographic blocks",
       x = NULL, y = "Rejection Rate (%)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

fig1 <- (p1 | p2 | p3) + plot_layout(widths = c(1.3, 0.9, 1.0))
ggsave(file.path(out_dir, "fig1_spatial_simulation.png"), fig1, width = 13.0, height = 4.4, dpi = 300)
ggsave(file.path(out_dir, "fig1_spatial_simulation.pdf"), fig1, width = 13.0, height = 4.4)
cat("Saved fig1_spatial_simulation.png/.pdf\n")
