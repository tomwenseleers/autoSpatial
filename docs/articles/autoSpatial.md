# Getting Started with autoSpatial

`autoSpatial` unifies **areal BYM2 disease mapping**, **continuous
2-D/3-D spatiotemporal GLMMs**, and **high-dimensional multivariate
spatial factor models** (Gaussian, Binomial, Poisson, NB2, ZINB, and
Gamma) inside a single compiled C++17 OpenMP Laplace-REML engine.

## 1. Exact Riebler-Scaled BYM2 Areal Disease Mapping

``` r

library(autoSpatial)

sim_a <- sim_spatial(N = 144L, S = 1L, family = "poisson", spatial_type = "bym2",
                     beta_true = 0.55, confound = 0.6, sigma_spatial = 0.7,
                     phi_bym2 = 0.75, seed = 1L)
fit_a <- spatial_glmm(sim_a$Y, sim_a$X, W = sim_a$W, family = "poisson", spatial_type = "bym2")
print(fit_a)
#> autoSpatial Univariate GLMM (poisson | spatial = bym2 | N = 144)
#>   BYM2 REML: sigma = 0.669, phi = 0.799 (spatial mixing) | edf = 60.1
#>   Log-lik = -240.44 | Converged = TRUE (2.950 s)
confint(fit_a)
#>          term  estimate         se     lower     upper        z       p_value
#> 1 (Intercept) 1.0769961 0.04675974 0.9853487 1.1686435 23.03255 2.200568e-117
#> 2          x1 0.6194742 0.03579379 0.5493197 0.6896288 17.30675  4.183786e-67
#> 3  BYM2:sigma 0.6692735 0.09333591 0.5092093 0.8796521       NA            NA
#> 4    BYM2:phi 0.7991917 0.24325186 0.1694490 0.9872833       NA            NA
```

## 2. Multivariate ZINB Spatial Factor Model (Visium-Style Transcriptomics)

``` r

sim_m <- sim_spatial(N = 400L, S = 20L, K_true = 3L, family = "zinb",
                     sigma_spatial = 0.85, pi0 = 0.20, seed = 2L)
fit_m <- spatial_glmm(sim_m$Y, sim_m$X, coords = sim_m$coords,
                      family = "zinb", n_knots = 5L, n_factors = "auto", ncores = 2L)
print(fit_m)
#> autoSpatial Multivariate Spatial Factor GLMM (zinb | spatial = bspline | N = 400 x S = 20)
#>   Spatial factors K = 3 | Log-lik = -15278.07 | Converged = TRUE (5 iters, 0.06 s)
```

## 3. Geographically Disjoint Spatial-Block Validation

``` r

sp <- split_spatial_blocks(coords = sim_m$coords, n_blocks = 12L, prop_train = 0.5, seed = 3L)
fit_tr <- spatial_glmm(sim_m$Y[sp$train_idx, 1L], sim_m$X[sp$train_idx, , drop = FALSE],
                       coords = sim_m$coords[sp$train_idx, ], family = "zinb", n_knots = 5L)
val <- validate_spatial(fit_tr, sim_m$Y[sp$val_idx, 1L], sim_m$X[sp$val_idx, , drop = FALSE],
                        coords_val = sim_m$coords[sp$val_idx, ], test = "spatial",
                        null_mode = "val_refit")
cat(sprintf("Disjoint-block spatial UI log(e) = %.2f | Confirmed = %s\n", val$log_e, val$confirmed))
#> Disjoint-block spatial UI log(e) = 27.62 | Confirmed = TRUE
```

## 4. Formula Interface, `emmeans`, `marginaleffects` & `DHARMa` Interoperability

[`spatial_glmm()`](https://tomwenseleers.github.io/autoSpatial/reference/spatial_glmm.md)
also supports standard R formulas (`y ~ trt + x1`) with native `stats`
([`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html)), `emmeans`,
`marginaleffects`, `DHARMa`, and `generics` (`tidy()`, `glance()`) S3
adapters:

``` r

set.seed(12)
coords_e <- cbind(runif(80L), runif(80L))
df_e <- data.frame(trt = factor(rep(c("Ctrl", "Treat"), length.out = 80L)),
                   x1 = rnorm(80L))
df_e$y <- rpois(80L, exp(0.8 + 0.6 * (df_e$trt == "Treat") + 0.5 * df_e$x1 +
                         0.4 * sin(2 * pi * coords_e[, 1])))

fit_fm <- spatial_glmm(y ~ trt + x1, data = df_e, coords = coords_e,
                       family = "poisson", n_knots = 4L, ncores = 1L)
emmeans::emmeans(fit_fm, ~ trt, type = "response")
#>  trt   rate    SE  df asymp.LCL asymp.UCL
#>  Ctrl  2.05 0.268 Inf      1.58      2.65
#>  Treat 3.71 0.339 Inf      3.11      4.44
#> 
#> Confidence level used: 0.95 
#> Intervals are back-transformed from the log scale
marginaleffects::avg_slopes(fit_fm, variables = "x1")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S 2.5 % 97.5 %
#>      1.66      0.289 5.76   <0.001 26.8   1.1   2.23
#> 
#> Term: x1
#> Type: response
#> Comparison: dY/dX
```
