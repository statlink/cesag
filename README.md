# Contaminated ESAG mixtures

The R package `cesag`, for the mixture models of the paper "Contaminated elliptically symmetric angular
Gaussian mixture model for clustering directional data with heavy tails or scatter" (manuscript,
2026).

## Models

| Name | Component of the mixture |
|---|---|
| `ESAG` | ESAG(mu, gamma) of Paine et al. (2018) |
| `CESAG-VV`, `CESAG-EV`, `CESAG-VE`, `CESAG-EE` | contaminated ESAG: delta ESAG(mu, gamma) + (1 - delta) ESAG(alpha mu, gamma) |
| `KMM` | Kent(kappa, beta) |
| `CKMM` | contaminated Kent of Dong and Melnykov (2024): delta Kent(kappa, beta) + (1 - delta) Kent(alpha kappa, beta) |
| `CKMM-S` | the same with Kent(alpha kappa, alpha beta), which keeps the shape |
| `SESPC` | SESPC(mu, gamma) of Tsagris and Alzeley (2025) |
| `ESAG+noise` | ESAG mixture with an additional uniform component |

The letters of the CESAG models say whether delta (first) and alpha (second) vary (V) or are equal
(E) across components. `"CESAG"` stands for the four models together. In all contaminated models,
delta is at least 0.5 and alpha lies between 0.01 and 0.999.

## Files

- `R/distributions.R`: parameters, random generation, density of a mixture
- `R/starts.R`: starting partitions
- `R/em.R`: EM algorithm
- `R/fit.R`: fitting and choice of K and of the model by BIC or ICL
- `src/core.cpp`: log-densities, and the objective of the M-step with its gradient
- `inst/example.R`: simulated data and the `quakes` data

## Use

A C++ compiler and the packages Rcpp and mclust are needed.

```r
install.packages(c("Rcpp", "mclust"))
install.packages("cesag_1.0.tar.gz", repos = NULL, type = "source")
```

`source(system.file("example.R", package = "cesag"), echo = TRUE)` runs the example; it takes about
a minute.

```r
library(cesag)
fit <- fit_mixture(y, K = 2, model = "CKMM-S")
res <- select_mixture(y, K_max = 6, model = c("ESAG", "CESAG"))
```

`y` is an n x 3 matrix of unit vectors. `fit_mixture()` returns the solution with K components; of
several models, such as the four of `"CESAG"`, it returns the one with the lowest BIC, or with the
lowest ICL if `criterion = "ICL"`. `select_mixture()` does this over K = 1, ..., K_max and returns
the solution (`best`), a table of all solutions (`table`) and the solutions themselves (`fits`). A
solution holds

- `model`, `K`, and `prob`, the mixing proportions;
- `par`, the parameters: `mu` (K x 3) and `gamma` (K x 2), or `kappa`, `beta` and `G` for the Kent
  models, where `G` is a list of K 3 x 3 matrices with the mean direction, the major axis and the
  minor axis in the columns; and `delta` and `alpha` for the contaminated models;
- `cluster`, and `scatter`, which is TRUE for the points identified as scatter;
- `loglik`, `n_par`, `BIC`, `ICL`, the posterior probabilities `tau` (component) and `nu` (primary
  subcomponent given the component), and `theta`, the parameters as the EM algorithm uses them.

For `ESAG+noise`, the last element of `prob` and the last column of `tau` belong to the uniform
component; its points have `cluster` 0 and `scatter` TRUE.

`em_control()` holds the settings of the algorithm. The simulations of the paper use the default of
8 random starting partitions. The likelihood of real data often has many local maxima, so more are
needed there, for example `control = em_control(n_random = 60)`; the paper combines several such
searches. The internal functions
`cesag:::r_mixture()` and `cesag:::d_mixture()` simulate from a mixture and evaluate its density.

## References

- Dong, A. and Melnykov, V. (2024). Contaminated Kent mixture model for clustering non-spherical
  directional data with heavy tails or scatter. Statistics and Probability Letters, 208, 110058.
- Kent, J. T. (1982). The Fisher-Bingham distribution on the sphere. Journal of the Royal
  Statistical Society, Series B, 44, 71-80.
- Paine, P. J., Preston, S. P., Tsagris, M. and Wood, A. T. A. (2018). An elliptically symmetric
  angular Gaussian distribution. Statistics and Computing, 28, 689-697.
- Tsagris, M. and Alzeley, O. (2025). Circular and spherical projected Cauchy distributions: a
  novel framework for directional data modelling. Australian and New Zealand Journal of Statistics,
  67, 77-103.
