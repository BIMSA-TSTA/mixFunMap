make_joint_gxe_test_fit <- function() {
  set.seed(1)
  n <- 12L
  ids <- paste0("id", seq_len(n))
  index <- 0:5
  genotype <- rep(0:1, each = n / 2)
  theta0 <- c(2, 0.7, 2.5, 2.6, 0.55, 3)
  beta <- c(0.15, 0.03, 0.1, 0.28, 0.06, 0.25)
  mean_fun <- mixFunMap:::make_logistic_joint_mean(theta0)
  theta <- t(vapply(genotype, function(g) theta0 + g * beta, numeric(6L)))
  pheno_joint <- sapply(seq_len(n), function(i) {
    mean_fun$mu(theta[i, ], c(index, index)) + stats::rnorm(12L, 0, 0.02)
  })
  colnames(pheno_joint) <- ids
  K <- diag(n)
  dimnames(K) <- list(ids, ids)
  Xnull <- matrix(1, n, 1L, dimnames = list(ids, "Intercept"))
  theta_null <- matrix(
    rep(theta0, n), n, 6L, byrow = TRUE,
    dimnames = list(ids, mean_fun$par_names)
  )
  fit <- list(
    usable = TRUE,
    converged = TRUE,
    pheno_env1 = pheno_joint[seq_along(index), , drop = FALSE],
    pheno_env2 = pheno_joint[length(index) + seq_along(index), , drop = FALSE],
    pheno_joint = pheno_joint,
    index = index,
    t_joint = c(index, index),
    Q = NULL,
    K = K,
    include_intercept = TRUE,
    mean = mean_fun,
    theta = theta_null,
    b_hat = theta0,
    u_hat = rep(0, n * 6L),
    Xfix = Xnull,
    phi = 0.4,
    gamma = c(0.05, 0.05),
    tau2 = rep(0.01, 6L),
    tau2_lower = rep(1e-6, 6L),
    tau2_upper = rep(50, 6L),
    resid_cov = list(
      kind = "sad1_shared_phi_separate_gamma",
      n_time_env = length(index),
      phi_upper = 0.999,
      fixed_phi = NULL,
      rho_upper = 0.95
    ),
    random_cov = list(kind = "diagonal"),
    damp_alpha = 0.5,
    sample_ids = ids
  )
  class(fit) <- c(
    "mixfunmap_joint_fit", "mixfunmap_fit", "mixfunmap_null", "list"
  )
  list(fit = fit, genotype = genotype, ids = ids)
}

test_that("joint parameter contrast maps [-I3, I3] by coefficient name", {
  fixture <- make_joint_gxe_test_fit()
  Xfix <- mixFunMap:::make_Xfix(
    fixture$genotype, NULL, length(fixture$genotype), TRUE
  )
  contrast <- mixFunMap:::make_joint_gxe_contrast(Xfix, fixture$fit$mean)
  snp_columns <- contrast$coefficient_map$active_index[
    contrast$coefficient_map$active &
      contrast$coefficient_map$covariate == "SNP"
  ]

  expect_equal(contrast$rank, 3L)
  expect_equal(unname(contrast$A[, snp_columns, drop = FALSE]),
               unname(cbind(-diag(3L), diag(3L))))
  expect_equal(as.numeric(contrast$d), rep(0, 3L))
})

test_that("joint GxE Wald equals the manual three-df quadratic form", {
  fixture <- make_joint_gxe_test_fit()
  Xfix <- mixFunMap:::make_Xfix(
    fixture$genotype, NULL, length(fixture$genotype), TRUE
  )
  contrast <- mixFunMap:::make_joint_gxe_contrast(Xfix, fixture$fit$mean)
  b <- seq_len(ncol(contrast$A)) / 10
  V <- diag(seq(0.2, 1.3, length.out = length(b)))
  delta <- as.numeric(contrast$A %*% b)
  covariance <- contrast$A %*% V %*% t(contrast$A)
  expected <- as.numeric(t(delta) %*% solve(covariance, delta))
  observed <- mixFunMap:::compute_joint_gxe_wald(b, V, contrast)

  expect_true(observed$ok)
  expect_equal(observed$statistic, expected, tolerance = 1e-10)
  expect_equal(observed$rank, 3L)
  expect_equal(observed$pval, pchisq(expected, 3L, lower.tail = FALSE))
})

test_that("joint scan is Wald-only and returns manuscript outputs", {
  fixture <- make_joint_gxe_test_fit()
  geno <- rbind(marker1 = fixture$genotype, marker2 = rev(fixture$genotype))
  colnames(geno) <- fixture$ids
  scan <- scan_mixfunmap(
    fixture$fit,
    geno,
    gxe_statistics = "wald",
    primary_gxe = "wald",
    max_outer_snp = 20L,
    tol_parameter = 0.1,
    tol_ml = 0.1,
    tol_curve = 0.1,
    return_curves = TRUE,
    cores = 1L
  )

  expect_s3_class(scan, "mixfunmap_joint_gxe_scan")
  expect_true(all(scan$beta[, "wald_valid"] == 1))
  expect_equal(scan$beta[, "pval"], scan$beta[, "wald_pval"])
  expect_equal(scan$M_valid, scan$M_valid_wald)
  expect_equal(scan$test_spec$df, 3L)
  expect_identical(scan$test_spec$statistics, "wald")
  expect_false(any(grepl("lrt|restricted", colnames(scan$beta))))
  expect_true(all(c(
    "snp_effect_env1", "snp_effect_env2", "gxe_effect_descriptive"
  ) %in% names(scan$curve_effects)))

  expect_error(
    scan_mixfunmap(fixture$fit, geno, gxe_statistics = c("wald", "p3d_lrt")),
    "only the Wald"
  )
})

test_that("serial and PSOCK joint GxE Wald scans agree", {
  fixture <- make_joint_gxe_test_fit()
  geno <- rbind(marker1 = fixture$genotype, marker2 = rev(fixture$genotype))
  colnames(geno) <- fixture$ids
  args <- list(
    fit = fixture$fit,
    geno = geno,
    test = "parameter_gxe",
    gxe_statistics = "wald",
    primary_gxe = "wald",
    max_outer_snp = 20L,
    tol_parameter = 0.1,
    tol_ml = 0.1,
    tol_curve = 0.1
  )
  serial <- do.call(scan_mixfunmap, c(args, list(cores = 1L)))
  parallel <- do.call(scan_mixfunmap, c(args, list(cores = 2L)))

  expect_equal(parallel$beta, serial$beta, tolerance = 1e-8)
  expect_equal(parallel$status, serial$status)
})

test_that("joint scan rejects invalid marker coding", {
  fixture <- make_joint_gxe_test_fit()
  bad <- rbind(bad = seq(0, 1.1, length.out = length(fixture$genotype)))
  colnames(bad) <- fixture$ids
  scan <- scan_mixfunmap(
    fixture$fit, bad, test = "parameter_gxe", genetic_model = "additive",
    max_outer_snp = 2L
  )
  expect_identical(scan$status$status, "invalid_genotype")
  expect_true(is.na(scan$beta[1, "pval"]))
})
