# mixFunMap

`mixFunMap` implements the mixed functional mapping workflow described in the
companion manuscript. Version 0.1.0 is the manuscript-aligned research release.

The package models a dynamic phenotype as a prespecified mean trajectory with
Q+K mixed-model correction, estimates the SNP-free model once, and reuses its
variance components during marker scanning.

## Key features

- Logistic, standard Gompertz, Legendre polynomial (LOP), and user-defined
  mean trajectories with analytic Jacobians.
- Q+K correction for population structure and kinship, with P3D reuse of
  null-model variance components during genome-wide scanning.
- Full-parameter, selected-parameter, and general linear Wald tests for marker
  effects on trajectory parameters.
- A joint two-environment logistic model with a three-degree-of-freedom
  genotype-by-environment Wald test.
- Genotype-specific curve reconstruction, dynamic genetic standard deviations,
  diagnostic plots, and manuscript comparator methods.

## Installation

Install the manuscript-aligned release directly from GitHub:

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("BIMSA-TSTA/mixFunMap", ref = "v0.1.0")

library(mixFunMap)
packageVersion("mixFunMap")
```

Installation from source requires a C++17 compiler. On Windows, install the
Rtools version matching your R installation. Package imports are installed by
`remotes`; `GMMAT` is optional and is needed only for the minP comparator.

## Data layout

- `pheno`: time/index points by samples.
- `geno`: markers by samples.
- `Q`: samples by population-structure covariates.
- `K`: samples by samples kinship matrix.
- `index`: one numeric value per phenotype row.

Named samples are aligned and audited by `prepare_mixfunmap_inputs()` or by the
high-level fitting functions.

```r
library(mixFunMap)

inputs <- prepare_mixfunmap_inputs(
  pheno = pheno,
  geno = geno,
  Q = Q,
  K = K,
  index = time
)
```

## Mean trajectories

The default logistic mean is

```text
A / (1 + exp(-K * (t - T0)))
```

The standard Gompertz mean is

```text
A * exp(-exp(-K * (t - T0)))
```

and satisfies `mu(T0) = A/e` with maximum slope `A*K/e`. Both models use the
parameter names `A`, `K`, and `T0`.

```r
logistic <- mean_logistic()
gompertz <- mean_gompertz()
lop4 <- mean_lop(degree = 4)
lop_bic <- mean_lop(degree = "auto", criterion = "BIC")
```

Sigmoid families are selected explicitly. Automatic logistic-versus-Gompertz
selection is intentionally not part of the manuscript-aligned API.

## Single environment analysis

```r
fit <- fit_mixfunmap(
  pheno = pheno,
  index = time,
  Q = Q,
  K = K,
  geno = geno,
  mean = mean_logistic()
)

scan <- scan_mixfunmap(fit, test = "wald")
curves <- estimate_genotype_curves(
  scan,
  geno = geno,
  snp = "top",
  background = "refit"
)
genetic_sd <- estimate_genetic_sd(curves, method = "conditional")

plot_fit(fit)
plot_qq(scan)
plot_manhattan(scan)
```

The fitted object contains the selected mean module, aligned sample metadata,
estimated trajectory parameters, and null-model variance components. The scan
object stores one row per marker in `scan$beta`, including parameter-effect
estimates, test statistics, p-values, convergence indicators, and adjusted
p-values where applicable.

Selected curve parameters or general linear hypotheses can be tested with
`snp_effect_parameters` and `snp_contrast`:

```r
scan_AK <- scan_mixfunmap(
  fit,
  test = "wald",
  snp_effect_parameters = c("A", "K")
)

contrast <- matrix(c(1, -1), nrow = 1,
                   dimnames = list("A_minus_K" = c("A", "K")))
scan_contrast <- scan_mixfunmap(
  fit,
  test = "wald",
  snp_effect_parameters = c("A", "K"),
  snp_contrast = contrast
)
```

`test = "p3d_lrt"` and `qkfunmap_scan()` remain available for the manuscript
simulation/reproduction workflow. Wald scanning is the primary public path.

## User defined mean and Jacobian

Use `mean_custom()` when the required trajectory is not one of the built-in
families. The mean and Jacobian must use the same parameter order declared in
`par_names`.

```r
quadratic_mean <- mean_custom(
  mu = function(theta, index) {
    theta[1] + theta[2] * index + theta[3] * index^2
  },
  jac = function(theta, index) {
    cbind(B0 = 1, B1 = index, B2 = index^2)
  },
  init = c(B0 = 0, B1 = 0, B2 = 0),
  par_names = c("B0", "B1", "B2"),
  name = "quadratic"
)

fit_custom <- fit_mixfunmap(
  pheno = pheno,
  index = time,
  Q = Q,
  K = K,
  mean = quadratic_mean
)
scan_custom <- scan_mixfunmap(fit_custom, geno = geno, test = "wald")
```

`init` may instead be `function(pheno, index)`. An optional
`clip(theta_mat, index)` function may enforce model-specific constraints and
must return a matrix with unchanged dimensions. Custom mean closures used in a
multicore scan must be serializable. The current joint two-environment model is
restricted to the built-in logistic mean.

## Joint two environment GxE analysis

The joint model fits separate logistic parameters for both environments and
tests the three-parameter hypothesis
`beta_env2 - beta_env1 = 0` for `A`, `K`, and `T0`.

```r
fit_joint <- fit_mixfunmap_joint(
  pheno_env1 = pheno_control,
  pheno_env2 = pheno_stress,
  index = time,
  Q = Q,
  K = K,
  geno = geno / 2,
  mean = mean_logistic(),
  cov_model = "correlated",
  kinship_cov = "diagonal",
  phi_mode = "fixed_one"
)

scan_joint <- scan_mixfunmap(
  fit_joint,
  geno = geno / 2,
  test = "parameter_gxe",
  genetic_model = "additive",
  genotype_levels = c(0, 1),
  gxe_statistics = "wald",
  primary_gxe = "wald"
)

plot_joint_fit(fit_joint)
```

`cov_model = "correlated"` estimates a cross-environment residual correlation;
`"independent"` fixes it to zero. Parameter-level kinship random effects follow
the diagonal covariance used in the manuscript.

## Manuscript comparators

The package retains the comparator implementations used by the analysis
scripts:

```r
ordinary_fit <- fit_ordinary_funmap(pheno, time)
ordinary_scan <- scan_ordinary_funmap(
  pheno, geno, time, null_fit = ordinary_fit
)
minp_scan <- scan_minp_gmmat(pheno, geno, time, Q = Q, K = K)
```

The exact optional arguments and returned diagnostics are documented in the
function help pages.

## Manuscript reproduction

Analysis-ready inputs, frozen results, and the scripts used for the simulation
study and four real-data applications are available in the
[mixFunMap Real-data-analysis repository](https://github.com/BIMSA-TSTA/mixFunMap_Real-data-analysis).
Running a script in its default mode redraws the corresponding main-text and
supplementary figures from the frozen results. Its optional `full` mode reruns
model fitting and genome-wide scans from the supplied inputs. The repository
README and script headers document the required packages, commands, model
settings, quality-control steps, and data provenance.

For help with the main workflow, start with:

```r
help(package = "mixFunMap")
?fit_mixfunmap
?scan_mixfunmap
?mean_custom
```

## License

`mixFunMap` is distributed under the MIT License. See `LICENSE` for details.
