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
