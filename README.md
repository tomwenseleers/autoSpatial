# autoSpatial: Fast Multivariate Spatiotemporal GLMMs, Spectral BYM2 Disease Mapping & Visium Spatial Factor Analysis

**`autoSpatial`** (v0.2.0) is a CRAN-pure, multithreaded R/C++17 OpenMP package unifying **exact Riebler-scaled areal BYM2 disease mapping**, **continuous 2-D/3-D spatiotemporal GLMMs**, and **Visium-scale multivariate spatial factor analysis** across Gaussian, Binomial, Poisson, Negative Binomial (`"nb"`), Zero-Inflated Negative Binomial (`"zinb"`), and Gamma outcomes with exposure offsets and native missingness (`NA`).

* **Documentation & Vignettes:** https://tomwenseleers.github.io/autoSpatial/
* **GitHub Repository:** https://github.com/tomwenseleers/autoSpatial
* **Preliminary manuscript draft (potential target journal: *JRSS: Series C*, 18 pp.):** [autoSpatial.pdf](autoSpatial-paper/autoSpatial.pdf)

## Key Methodological Features

1. **Exact Riebler-Scaled BYM2 Spectral Laplace-REML (`bym2_precision()`):** Diagonalises the scaled Besag ICAR graph Laplacian $\mathbf{Q}_*$ so that the exact BYM2 prior covariance $\sigma^2(\phi \mathbf{Q}_*^+ + (1-\phi)\mathbf{I}_N)$ is diagonal in the eigen-basis, solving exact 2-D Laplace REML over $(\sigma^2, \phi)$ with curvature SEs.
2. **Continuous 2-D/3-D B-Spline & MatÃ©rn Basis Fields (`spatial_basis()`):** Closed-form Fellner--Schall Wood REML smoothness selection with spatial-confounding Schur-complement covariances and spatial-block Huber--White sandwich CIs (`confint()`).
3. **Visium-Scale Multivariate ZINB Spatial Factor Models (`spatial_glmm()`):** Column-major OpenMP alternating Fisher-Newton with pure C++17 thread-safe digamma/trigamma dispersion updates, per-factor Fellner--Schall REML smoothness, and unknown-noise Gavish--Donoho automatic spatial rank selection.
4. **Geographically Disjoint Spatial-Block Validation (`split_spatial_blocks()`, `validate_spatial()`):** Eliminates spatial leakage across geographic blocks while providing exact finite-sample marginal Laplace Universal Inference e-values (`val_refit`) and block-clustered predictive tests (`train_refit`).

## Installation

```r
remotes::install_github("tomwenseleers/autoSpatial", subdir = "autoSpatial")
```

## Head-to-Head Real-Data Areal Disease & Spatial Econometrics Benchmarks

| Real Spatial Cohort | Method | Wall Time (s) | Primary Slope (SE) | Highlights |
|---|---|---:|---:|---|
| **Greater Glasgow Resp.** ($N=271$ `sf`) | **`autoSpatial` (BYM2 REML)** | **1.86** | **0.2459 (0.0142)** | **2.8x faster than `CARBayes` (`5.16 s`, `0.2454`)**; 1.7x faster than `spaMM` (`3.14 s`) |
| **North Carolina SIDS** ($N=100$ `sf`) | **`autoSpatial` (BYM2 REML)** | **0.75** | **1.953 (0.314)** | **5.1x faster than `CARBayes` (`3.84 s`, `1.888`)**; block UI $\log e = +3.19$ |
| **Boston Housing & NOx** ($N=506$) | **`autoSpatial` (B-spline REML)** | **0.06** | **-0.1843 (0.1186)** | **75x faster than `CARBayes` (`4.53 s`)**; faster than `mgcv` (`0.08 s`) |
| Boston Housing & NOx ($N=506$) | `autoSpatial` (Dense BYM2) | 144.05 | -0.1309 (0.1636) | Matches `CARBayes` (`-0.1224`, SE `0.1545`) closely; documents dense $O(N^3)$ boundary |

![True NC SIDS sf polygon BYM2 map, Boston 506-tract NOx concordance, and areal runtime comparison](autoSpatial/man/figures/fig4_competitor_and_choropleth.png)

## Additional Flagship Highlights

### 1. Spatial Confounding, Automatic ZINB Rank & Spatial-Block Validation

Under strong spatial confounding ($r = 0.65$), naive non-spatial GLMs collapse to **0--8%** empirical 95% CI coverage, whereas `autoSpatial` reaches **100% observed / 95.0% sandwich** coverage on continuous NB2 (`f_cor = 0.941`, vs. `0%` naive) and **80%** on ZINB (`f_cor = 0.897`). Automatic ZINB spatial rank recovers exact $K = 0$ in **13/15** null runs and exact $K = 3$ in **14/15** signal runs (canonical correlation **0.992**). Across 100 geographically disjoint null splits, exact marginal UI incurs **0/100 (0.0%)** false positives (`train_refit`: **4/100, 4.0%**) with **100% / 90%** signal power.

![Adversarial spatial confounding, ZINB rank, and geographic-block validation benchmarks](autoSpatial/man/figures/fig1_spatial_simulation.png)

### 2. 10,000-Spot x 100-Gene Visium-Scale ZINB Spatial Transcriptomics

On 10,000 spatial spots x 100 ZINB genes (1,000,000 entries, 47.2% zeros, spatially confounded perturbation), `autoSpatial` scales from **14.36 s (1 thread)** to **4.92 s (4 threads)** to **2.97 s (8 threads, 4.8x speedup)**, recovering the 4 true tissue spatial domains at **canonical correlation 0.9990**, reducing confounded DE RMSE by **24x** (**0.015** vs. **0.362** naive), and achieving **exact 95.0% sandwich / 96.0% observed 95% CI coverage** (vs. **4.0%** naive).

![10,000-spot x 100-gene Visium ZINB scaling, tissue domains, and confounded DE recovery](autoSpatial/man/figures/fig3_visium10k_scaling.png)

## Quick Start

```r
library(autoSpatial)

sim <- sim_spatial(N = 400, S = 20, K_true = 3, family = "zinb", seed = 1)
fit <- spatial_glmm(sim$Y, sim$X, coords = sim$coords, family = "zinb",
                    n_factors = "auto", ncores = 4)
print(fit)
head(confint(fit, se_type = "sandwich"))

# Formula interface + native emmeans / marginaleffects / effects / DHARMa interoperability
# fit_fm <- spatial_glmm(y ~ trt + x1, data = df, coords = coords, family = "poisson")
# emmeans::emmeans(fit_fm, ~ trt, type = "response"); plot(effects::allEffects(fit_fm)); marginaleffects::avg_slopes(fit_fm, variables = "x1")
```

## Citation

To cite **autoSpatial** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoSpatial")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoSpatial/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoSpatial: Fast Multivariate Spatiotemporal GLMMs, BYM2 Disease Mapping and Spatial Transcriptomics*. R package version 0.2.0, <https://tomwenseleers.github.io/autoSpatial/>.

```bibtex
@Manual{autospatial_pkg,
  title  = {autoSpatial: Fast Multivariate Spatiotemporal GLMMs, BYM2 Disease Mapping and Spatial Transcriptomics},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoSpatial/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoSpatial: Fast Multivariate Spatiotemporal GLMMs, Spectral BYM2 Disease Mapping, and Visium-Scale Spatial Factor Analysis*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoSpatial/blob/main/autoSpatial-paper/autoSpatial.pdf>.

```bibtex
@Misc{autospatial_paper,
  title        = {autoSpatial: Fast Multivariate Spatiotemporal GLMMs, Spectral BYM2 Disease Mapping, and Visium-Scale Spatial Factor Analysis},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoSpatial/blob/main/autoSpatial-paper/autoSpatial.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation and manuscript. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.