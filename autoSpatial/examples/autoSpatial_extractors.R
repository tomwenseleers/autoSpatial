# Formula-fitted spatial ecology survey demonstrating all stats S3 extractor methods
set.seed(12L)
n <- 140L
coords <- cbind(x = runif(n), y = runif(n))
f_sp <- sin(2 * pi * coords[, 1]) * cos(pi * coords[, 2])
df <- data.frame(
  habitat    = factor(rep(c("meadow", "forest"), length.out = n)),
  rainfall   = rnorm(n),
  log_effort = log(runif(n, 0.8, 2.5))
)
df$species_count <- rpois(
  n, exp(0.7 + 0.55 * (df$habitat == "forest") + 0.45 * df$rainfall +
         0.5 * f_sp + df$log_effort)
)

fit <- spatial_glmm(
  species_count ~ habitat + rainfall + offset(log_effort),
  data = df, coords = coords, family = "poisson",
  spatial_type = "bspline", n_knots = 5L, ncores = 1L
)

# Coefficients, spatial-block sandwich & Schur observed vcov, and model metadata
coef(fit)
round(vcov(fit, type = "sandwich"), 4)
round(vcov(fit, type = "observed"), 4)
c(nobs = nobs(fit), logLik = as.numeric(logLik(fit)))
formula(fit)
attr(terms(fit), "term.labels")
head(model.frame(fit), 4)

# Fitted counts, marginal predictions at new sites, and parametric simulations
head(fitted(fit), 5)
new_sites <- data.frame(
  habitat = factor(c("meadow", "forest"), levels = levels(df$habitat)),
  rainfall = c(0, 1),
  log_effort = c(0, 0)
)
predict(fit, newdata = new_sites, type = "response")
head(simulate(fit, nsim = 4L, seed = 1L), 4)

# Optional tidy / glance methods when 'generics' is installed
if (requireNamespace("generics", quietly = TRUE)) {
  generics::tidy(fit, conf.int = TRUE)
  generics::glance(fit)
}
