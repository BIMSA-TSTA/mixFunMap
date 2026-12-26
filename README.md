# mixFunMap

`mixFunMap` is an R package for mapping genetic effects on longitudinal traits while accounting for population structure and kinship.

## Installation

Source installation requires a C++17 compiler. On Windows, install the Rtools release that matches your R version.

**Install version 0.1.1 from GitHub** in a fresh R session.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("BIMSA-TSTA/mixFunMap", ref = "v0.1.1", upgrade = "never")
```

**Install from a local checkout** by starting R at the root of this repository, where `DESCRIPTION` and `NAMESPACE` are located.

```r
deps <- c("Rcpp", "RcppArmadillo", "RcppEigen", "Matrix", "ggplot2", "rlang", "vctrs")
missing <- setdiff(deps, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
install.packages(normalizePath("."), repos = NULL, type = "source", INSTALL_opts = "--clean")
```

The [manuscript scripts and data](https://github.com/BIMSA-TSTA/mixFunMap_Real-data-analysis/tree/v0.1.1) are in a separate repository. The examples below are self-contained.

## Usage

### Example data

Use the same sample IDs across matrices. Phenotypes and genotypes have samples in columns. The rows of `pheno` follow `time`, and the rows of `geno` represent markers. The optional covariate matrix `Q` has samples in rows. The kinship matrix `K` has samples on both axes.

```r
library(mixFunMap)
set.seed(42)

ids <- paste0("S", 1:40)
time <- 1:10
geno <- matrix(rbinom(100 * 40, 2, 0.35), nrow = 100,
               dimnames = list(paste0("M", 1:100), ids))
Q <- matrix(rep(0:1, each = 20), ncol = 1, dimnames = list(ids, "group"))
K <- kinship_vanraden(geno)

amplitude <- 1 + 0.12 * geno[1, ] + rnorm(40, sd = 0.05)
pheno <- outer(plogis(0.8 * (time - 5)), amplitude) + rnorm(400, sd = 0.04)
colnames(pheno) <- ids
```

### Single environment

```r
fit <- fit_mixfunmap(pheno, time, Q = Q, K = K, geno = geno, mean = mean_logistic())
scan <- scan_mixfunmap(fit, test = "wald")
head(scan$beta)

plot_fit(fit)
plot_qq(scan)
plot_manhattan(scan)

curves <- estimate_genotype_curves(scan, geno = geno, snp = "top")
genetic_sd <- estimate_genetic_sd(curves, method = "conditional")
```

To test selected parameters or a linear contrast, reuse the fitted model.

```r
scan_AK <- scan_mixfunmap(fit, snp_effect_parameters = c("A", "K"))
contrast <- matrix(c(1, -1), nrow = 1, dimnames = list("A_minus_K", c("A", "K")))
scan_contrast <- scan_mixfunmap(fit, snp_effect_parameters = c("A", "K"),
                               snp_contrast = contrast)
```

### Mean and residual models

Use `mean_gompertz()`, `mean_lop(degree = 4)` or a custom mean in place of `mean_logistic()`.

```r
quadratic <- mean_custom(
  mu = function(theta, index) theta[1] + theta[2] * index + theta[3] * index^2,
  jac = function(theta, index) cbind(1, index, index^2),
  init = c(0, 0, 0), par_names = c("B0", "B1", "B2")
)
fit_custom <- fit_mixfunmap(pheno, time, Q = Q, K = K, mean = quadratic)
scan_custom <- scan_mixfunmap(fit_custom, geno = geno)
```

To select the mean and residual models automatically, use the following call.

```r
fit_auto <- fit_mixfunmap(
  pheno, time, Q = Q, K = K,
  mean = mean_auto(c("logistic", "gompertz"), criterion = "BIC"),
  residual = residual_auto(c("iid", "ar1", "sad1"), criterion = "BIC")
)
fit_auto$mean$model_selection
fit_auto$residual_selection
```

### Two environments

Use paired phenotype matrices with matching samples and observation times.

```r
pheno2 <- outer(plogis(0.7 * (time - 6)), amplitude) + rnorm(400, sd = 0.04)
colnames(pheno2) <- ids

joint <- fit_mixfunmap_joint(
  pheno_env1 = pheno, pheno_env2 = pheno2, index = time,
  Q = Q, K = K, mean = mean_logistic(), cov_model = "correlated"
)
gxe <- scan_mixfunmap(joint, geno = geno / 2, test = "parameter_gxe",
                      genetic_model = "additive", genotype_levels = c(0, 1))
head(gxe$beta)
plot_joint_fit(joint)
```

### Other scans

Install `GMMAT` to run `scan_minp_gmmat()`.

```r
null <- fit_ordinary_funmap(pheno, time)
fm <- scan_ordinary_funmap(pheno, geno, time, null_fit = null)
minp <- scan_minp_gmmat(pheno, geno, time, Q = Q, K = K)
```

For function documentation, run `help(package = "mixFunMap")`.

## License

[MIT](LICENSE.md)
