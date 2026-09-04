make_subspace_fixture <- function(seed = 901L) {
  set.seed(seed)
  n <- 14L
  time <- seq(1, 7)
  geno <- matrix(stats::rbinom(5L * n, 1, 0.4), nrow = 5L)
  geno[, 1:2] <- c(0, 1)
  rownames(geno) <- paste0("snp", seq_len(nrow(geno)))
  theta <- c(A = 1.05, K = 0.75, T0 = 3.6)
  pheno <- vapply(seq_len(n), function(i) {
    logistic_mu(
      theta + c(A = 0.09 * geno[1, i], K = 0.05 * geno[1, i], T0 = 0),
      time
    ) + stats::rnorm(length(time), sd = 0.012)
  }, numeric(length(time)))
  sample_ids <- paste0("id", seq_len(n))
  colnames(pheno) <- colnames(geno) <- sample_ids
  K <- diag(n)
  dimnames(K) <- list(sample_ids, sample_ids)
  fit <- qkfunmap_null(
    pheno = pheno,
    t = time,
    K = K,
    mean = mean_logistic(),
    max_outer = 3,
    max_reml_optim = 8,
    verbose = FALSE,
    damp_alpha = 0.3
  )
  fit$sample_ids <- sample_ids
  list(pheno = pheno, time = time, geno = geno, K = K, fit = fit)
}

test_that("parameter-subspace validation is strict and canonical", {
  resolve <- getFromNamespace("resolve_snp_effect_parameters", "mixFunMap")
  mean_fun <- mean_logistic()

  expect_identical(resolve(mean_fun, NULL), c("A", "K", "T0"))
  expect_identical(resolve(mean_fun, c("T0", "A")), c("A", "T0"))
  expect_error(resolve(mean_fun, character()), "non-empty")
  expect_error(resolve(mean_fun, c("A", "A")), "unique")
  expect_error(resolve(mean_fun, c("A", "k")), "Unknown")
  expect_error(resolve(mean_fun, c("A", NA_character_)), "NA or empty")
})

test_that("NULL and explicit all-parameter scans preserve the default 3-df path", {
  fixture <- make_subspace_fixture()
  default <- qkfunmap_scan(
    fixture$fit, fixture$geno, cores = 1, max_outer_snp = 2
  )
  explicit <- qkfunmap_scan(
    fixture$fit, fixture$geno, cores = 1, max_outer_snp = 2,
    snp_effect_parameters = c("A", "K", "T0")
  )

  expect_equal(default$beta, explicit$beta, tolerance = 0)
  expect_identical(default$test_spec$df, 3L)
  expect_identical(default$test_spec$excluded_parameters, character())
  expect_true(all(c("wald3df", "lrt3df") %in% colnames(default$beta)))
})

test_that("reduced logistic scan estimates only A and K SNP effects", {
  fixture <- make_subspace_fixture()
  scan <- qkfunmap_scan(
    fixture$fit, fixture$geno, cores = 1, max_outer_snp = 3,
    snp_effect_parameters = c("A", "K")
  )

  expect_identical(scan$test_spec$mode, "reduced")
  expect_identical(scan$test_spec$effect_parameters, c("A", "K"))
  expect_identical(scan$test_spec$excluded_parameters, "T0")
  expect_identical(scan$test_spec$df, 2L)
  expect_true(all(c("wald2df", "lrt2df") %in% colnames(scan$beta)))
  valid <- scan$beta[, "converged"] == 1
  expect_true(any(valid))
  expect_equal(unname(scan$beta[valid, "betaT0"]), rep(0, sum(valid)), tolerance = 0)
  expect_true(is.finite(fixture$fit$tau2[3]))
  expect_gt(fixture$fit$tau2[3], 0)
})

test_that("reduced Wald statistic agrees with its active covariance block", {
  fixture <- make_subspace_fixture()
  mean_fun <- fixture$fit$mean
  snp <- as.numeric(fixture$geno[1, ])
  make_Xfix_internal <- getFromNamespace("make_Xfix", "mixFunMap")
  make_mask <- getFromNamespace("make_snp_fixed_effect_mask", "mixFunMap")
  expand_coef <- getFromNamespace("expand_fixed_effect_coefficients", "mixFunMap")
  coefficient_map <- getFromNamespace("fixed_effect_coefficient_map", "mixFunMap")
  test_one <- getFromNamespace("wald_test_snp", "mixFunMap")

  Xfix <- make_Xfix_internal(
    snp_vec = snp, Q = NULL, n = length(snp), include_intercept = TRUE
  )
  mask <- make_mask(Xfix, mean_fun, c("A", "K"))
  fit1 <- fit_curve_param_LMM(
    pheno = fixture$pheno,
    t = fixture$time,
    Xfix = Xfix,
    K = fixture$K,
    max_outer = 3,
    tol_theta = 0.1,
    fix_var = TRUE,
    var_init = list(
      phi = fixture$fit$phi[1],
      gamma = fixture$fit$gamma[1],
      tau2 = fixture$fit$tau2
    ),
    theta_init = fixture$fit$theta,
    verbose = FALSE,
    mean_fun = mean_fun,
    fixed_effect_mask = mask
  )
  map <- coefficient_map(Xfix, mean_fun, mask)
  active_snp <- map$active & map$covariate == "SNP"
  b_full <- expand_coef(fit1$b_hat, mask, Xfix, mean_fun)
  B <- matrix(b_full, nrow = ncol(Xfix), ncol = mean_fun$npar)
  beta2 <- B[match("SNP", colnames(Xfix)), c(1, 2)]
  idx <- map$active_index[active_snp]
  V2 <- fit1$Vbeta[idx, idx, drop = FALSE]
  manual <- drop(crossprod(beta2, solve(V2, beta2)))

  result <- test_one(
    pheno = fixture$pheno,
    t = fixture$time,
    snp_vec = snp,
    Q = NULL,
    K = fixture$K,
    fit_null = fixture$fit,
    max_outer_snp = 3,
    tol_theta = 0.1,
    verbose = FALSE,
    mean_fun = mean_fun,
    snp_effect_parameters = c("A", "K")
  )
  expect_equal(unname(result["wald2df"]), manual, tolerance = 1e-8)
  expect_equal(
    unname(result["wald_pval"]),
    stats::pchisq(manual, df = 2, lower.tail = FALSE),
    tolerance = 1e-12
  )
})

test_that("P3D LRT uses the selected parameter count", {
  fixture <- make_subspace_fixture()
  scan <- qkfunmap_scan(
    fixture$fit, fixture$geno[1:2, , drop = FALSE],
    cores = 1, max_outer_snp = 3, tol_theta = 0.5,
    test = "p3d_lrt", snp_effect_parameters = c("A", "K")
  )
  expect_identical(scan$test_spec$primary_test, "p3d_lrt")
  expect_equal(scan$beta[, "pval"], scan$beta[, "lrt_pval"])
  expect_equal(
    scan$beta[, "lrt_pval"],
    stats::pchisq(scan$beta[, "lrt2df"], df = 2, lower.tail = FALSE),
    tolerance = 1e-12
  )
})

test_that("arbitrary parameter subsets build valid masks for modular means", {
  make_Xfix_internal <- getFromNamespace("make_Xfix", "mixFunMap")
  make_mask <- getFromNamespace("make_snp_fixed_effect_mask", "mixFunMap")
  Xfix <- make_Xfix_internal(
    snp_vec = rep(c(0, 1), 4), Q = matrix(seq_len(16), 8, 2),
    include_intercept = TRUE
  )
  means <- list(
    mean_gompertz(),
    mean_logistic(),
    mean_lop(degree = 3),
    mean_custom(
      function(theta, index) theta[1] + theta[2] * index + theta[3] * index^2,
      function(theta, index) cbind(B0 = 1, B1 = index, B2 = index^2),
      init = c(0, 0, 0), par_names = c("B0", "B1", "B2")
    )
  )
  subsets <- list(c("A", "T0"), c("T0"), c("L0", "L3"), c("B0", "B2"))

  for (i in seq_along(means)) {
    mask <- make_mask(Xfix, means[[i]], subsets[[i]])
    expect_identical(dim(mask), c(ncol(Xfix), means[[i]]$npar))
    expect_identical(
      colnames(mask)[mask["SNP", ]],
      means[[i]]$par_names[means[[i]]$par_names %in% subsets[[i]]]
    )
    expect_true(all(mask[setdiff(rownames(mask), "SNP"), , drop = FALSE]))
  }
})

test_that("reduced scan keeps failure rows and effect curves well defined", {
  fixture <- make_subspace_fixture()
  geno <- rbind(fixture$geno[1, ], monomorphic = 0)
  rownames(geno)[1] <- "variable"
  scan <- qkfunmap_scan(
    fixture$fit, geno, cores = 1, max_outer_snp = 3,
    snp_effect_parameters = c("A", "K")
  )
  expect_equal(scan$beta["monomorphic", "converged"], 0)
  expect_true(all(is.na(scan$beta["monomorphic", c("betaA", "betaK", "betaT0")])))

  curves <- estimate_genotype_curves(
    scan, geno = geno, snp = "variable", background = "null_centered"
  )
  beta <- curves$beta$estimate
  names(beta) <- curves$beta$parameter
  expect_equal(beta[["T0"]], 0, tolerance = 0)
  expect_identical(curves$effect_parameters, c("A", "K"))
  genetic_sd <- estimate_genetic_sd(curves)
  expect_true(all(is.finite(genetic_sd$curve$genetic_sd)))
})

test_that("SNPs collinear with nuisance fixed effects are invalid for Wald and LRT", {
  fixture <- make_subspace_fixture()
  genotype <- rep(0:1, length.out = ncol(fixture$pheno))
  Q <- matrix(genotype - mean(genotype), ncol = 1L)
  fit <- qkfunmap_null(
    pheno = fixture$pheno,
    t = fixture$time,
    Q = Q,
    K = fixture$K,
    mean = mean_logistic(),
    max_outer = 3,
    max_reml_optim = 8,
    verbose = FALSE
  )
  geno <- matrix(genotype, nrow = 1L, dimnames = list("collinear", NULL))

  for (test in c("wald", "p3d_lrt")) {
    scan <- qkfunmap_scan(
      fit, geno, test = test, cores = 1, max_outer_snp = 2,
      snp_effect_parameters = c("A", "K")
    )
    expect_equal(scan$beta["collinear", "converged"], 0)
    expect_true(is.na(scan$beta["collinear", "pval"]))
    expect_true(all(is.na(scan$beta["collinear", c("betaA", "betaK", "betaT0")])))
    expect_identical(scan$test_spec$df, 2L)
  }
})

test_that("serial and parallel reduced scans agree", {
  fixture <- make_subspace_fixture()
  serial <- qkfunmap_scan(
    fixture$fit, fixture$geno[1:3, , drop = FALSE],
    cores = 1, max_outer_snp = 2,
    snp_effect_parameters = c("A", "K")
  )
  parallel <- qkfunmap_scan(
    fixture$fit, fixture$geno[1:3, , drop = FALSE],
    cores = 2, max_outer_snp = 2,
    snp_effect_parameters = c("A", "K")
  )
  expect_equal(serial$beta, parallel$beta, tolerance = 1e-10)
})
