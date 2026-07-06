# mixFunMap

`mixFunMap` is an early R package prototype for mixed functional mapping of
dynamic traits. The first implementation focuses on the existing Gompertz
Q+K model:

- Gompertz mean curve for dynamic traits.
- Population structure or covariates through `Q`.
- Kinship correction through `K`.
- P3D-style null variance estimation and SNP scanning.
- Joint Wald test for SNP effects on curve parameters.

This package is being refactored from the working scripts in `code/`.

## Unified workflow

The recommended package workflow is now:

```r
library(mixFunMap)

sim <- simulate_gompertz_qtl(n = 80, m = 150, target_snr = 6)

fit <- fit_mixfunmap(
  pheno = sim$pheno,
  index = sim$time,
  Q = sim$Q,
  K = sim$K,
  mean = mean_sigmoid(family = "auto", criterion = "rmse"),
  engine = "auto",
  max_outer = 6,
  verbose = FALSE
)

scan <- scan_mixfunmap(fit, sim$geno, max_outer_snp = 2)
eff <- estimate_effect(scan, snp = "top")

plot_fit(fit)
plot_qq(scan)
plot_manhattan(scan)
plot_effect(eff)
```

Plotting helpers return `ggplot` objects, so they can be customized or saved
with `ggplot2::ggsave()`.

`mean_sigmoid(family = "auto")` compares Gompertz and logistic mean curves
using all samples before genome-wide scanning. Because both curves use three
parameters, the default selection criterion is goodness of fit (`rmse`) rather
than AIC/BIC.

## LOP flexible trajectory

For trajectories without a clear sigmoid form, use Legendre orthogonal
polynomials:

```r
fit_lop <- fit_mixfunmap(
  pheno = sim$pheno,
  index = sim$time,
  Q = sim$Q,
  K = sim$K,
  mean = mean_lop(degree = "auto", criterion = "BIC"),
  verbose = FALSE
)
```

LOP degree selection is based on the population-average trajectory and is fixed
before SNP scanning. It is not re-selected marker by marker.

## Two-environment sigmoid difference

For plasticity or treatment-response traits measured in two environments:

```r
fit_diff <- fit_mixfunmap_diff(
  pheno_env1 = y_control,
  pheno_env2 = y_treatment,
  index = time,
  Q = Q,
  K = K,
  mean = mean_sigmoid_diff(family = "auto"),
  cov_model = "sad1_sum",
  verbose = FALSE
)

scan_diff <- scan_mixfunmap(fit_diff, geno, max_outer_snp = 2)
eff_diff <- estimate_effect(scan_diff, snp = "top")

plot_diff_fit(fit_diff)
plot_effect(eff_diff)
```

The difference module compares only `gompertz + gompertz` against
`logistic + logistic` when `family = "auto"`. Mixed families across
environments are intentionally not supported in the first implementation.
The default residual model for the difference curve is
`Sigma_D = Sigma_env1 + Sigma_env2`.

## Simulation quick start

```r
library(mixFunMap)

sim <- simulate_gompertz_qtl(n = 80, m = 150, target_snr = 6)
run <- run_simulation_once(sim, model = "QK")
evaluate_scan_once(run$scan, qtl = sim$qtl, effect = sim$effect)

power_res <- benchmark_power(n_rep = 5, n = 80, m = 150)
summarise_simulation(power_res, group_vars = c("model", "effect_id"))
```

## Solver options

Installed builds can use the accelerated C++ solvers:

```r
fit0 <- qkfunmap_null(pheno, t = time, K = K, solver = "henderson")
scan <- qkfunmap_scan(fit0, geno, solver = "henderson", cores = 4)
```

Available solvers are:

- `"henderson"`: C++ Henderson mixed model equation solver; default and fastest for larger `n`.
- `"cpp_dense"`: C++ implementation of the original dense marginal covariance solver.
- `"R_dense"`: original R implementation, kept for debugging and validation.
