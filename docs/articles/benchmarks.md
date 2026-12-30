# Head-to-Head Areal Disease Mapping, Boston Econometrics & 10,000-Spot Visium ZINB

All results below reproduce directly from
`benchmarks/01_simulation_benchmarks.R`,
`benchmarks/02_disease_mapping_and_visium.R`, and
`benchmarks/03_competitor_benchmarks.R`.

## 1. Head-to-Head Real Polygon Benchmarks (`CARBayes`, `spaMM`, `mgcv`, `spatialreg`)

- **Greater Glasgow Respiratory Disease
  ([`CARBayesdata::GGHB.IZ`](https://rdrr.io/pkg/CARBayesdata/man/GGHB.IZ.html),
  271 `sf` polygons):** `autoSpatial` BYM2 REML converges in **1.86 s**
  (`incomedep` = `0.2459`, SE `0.0142`), matching 25,000-iteration
  `CARBayes` MCMC (`0.2454`, SE `0.0151`, **5.16 s — 2.8x slower**) and
  `spaMM` CAR Laplace (`0.2443`, SE `0.0153`, **3.14 s — 1.7x slower**).
- **North Carolina SIDS (`spData/shapes/sids.gpkg`, 100 `sf`
  counties):** `autoSpatial` BYM2 REML finishes in **0.75 s** (`nwbir` =
  `1.953`, SE `0.314`), running **5.1x faster than `CARBayes`
  (`3.84 s`)** and **1.7x faster than `spaMM` (`1.24 s`)**, with
  disjoint geographic-block Universal Inference confirmation
  $`\log e = +3.19`$.
- **Boston Housing & NOx Pollution
  ([`spData::boston.c`](https://jakubnowosad.com/spData/reference/boston.html),
  506 census tracts):** Full dense BYM2 matches `CARBayes` closely
  (`NOX_sq = -0.1309` vs. `-0.1224`, documenting the dense $`O(N^3)`$
  BYM2 boundary at `144.05 s`), while low-rank continuous `autoSpatial`
  B-spline REML fits all 506 tracts in **0.060 s** (**75x faster than
  `CARBayes`**).

![True NC SIDS sf polygon BYM2 map, Boston 506-tract NOx concordance,
and areal runtime
comparison](figures/fig4_competitor_and_choropleth.png)

True NC SIDS sf polygon BYM2 map, Boston 506-tract NOx concordance, and
areal runtime comparison

## 2. Spatial Confounding, Automatic ZINB Rank & Disjoint-Block Validation

Under regional spatial confounding ($`r = 0.65`$), naive non-spatial
GLMs collapse to **0–8%** 95% CI coverage, whereas `autoSpatial` reaches
**100% observed / 95.0% sandwich** coverage on continuous NB2
(`f_cor = 0.941`) and **80%** on ZINB. Automatic ZINB spatial rank
recovers exact $`K = 0`$ in **13/15** null runs and exact $`K = 3`$ in
**14/15** signal runs (CC **0.992**). Across 100 geographically disjoint
12-block null splits, exact marginal Universal Inference incurs **0/100
(0.0%)** false positives (`train_refit`: **4/100, 4.0%**) with **100% /
90%** signal power.

![Adversarial spatial confounding, ZINB rank, and spatial-block
validation benchmarks](figures/fig1_spatial_simulation.png)

Adversarial spatial confounding, ZINB rank, and spatial-block validation
benchmarks

## 3. NC SIDS Empirical-Bayes Shrinkage & 10,000-Spot Visium-Scale ZINB Spatial Transcriptomics

| OpenMP Threads | Wall Time (s) | Speedup | Subspace CC | Gene DE RMSE | Gene 95% CI Cov (Sand / Obs) |
|:--:|:--:|:--:|:--:|:--:|:--:|
| 1 | 14.36 | 1.0x | 0.9990 | 0.015 | 95.0% / 96.0% |
| 4 | 4.92 | 2.9x | 0.9990 | 0.015 | 95.0% / 96.0% |
| **8** | **2.97** | **4.8x** | **0.9990** | **0.015** | **95.0% / 96.0%** |
| Naive non-spatial ZINB | – | – | – | 0.362 | 4.0% |

![North Carolina SIDS BYM2 spatial relative risk and empirical Bayes
shrinkage](figures/fig2_nc_sids_bym2.png)![10,000-spot Visium ZINB
scaling, recovered spatial domain, and confounded DE gene
recovery](figures/fig3_visium10k_scaling.png)
