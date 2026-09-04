test_that("conditional genetic SD averages variances before taking a square root", {
  individual <- expand.grid(
    marker = "m1",
    sample_id = c("i1", "i2"),
    index = c(1, 2),
    genotype = c(0, 1),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  individual$fitted <- with(
    individual,
    ifelse(sample_id == "i1", 1, 4) +
      ifelse(index == 1, 0, 2) +
      ifelse(genotype == 0, 0, ifelse(sample_id == "i1", 2, 4))
  )
  population <- stats::aggregate(
    fitted ~ marker + index + genotype,
    individual,
    mean
  )
  population$n_genotype <- 1L
  population$weight <- 0.5
  population$observed_mean <- population$observed_se <- NA_real_
  frequencies <- data.frame(
    marker = "m1", genotype = c(0, 1),
    n_genotype = c(1L, 1L), weight = c(0.5, 0.5)
  )
  curves <- list(
    curves = population,
    individual_curves = individual,
    genotype_frequencies = frequencies,
    markers = "m1",
    background = "refit"
  )
  class(curves) <- c("mixfunmap_genotype_curves", "list")

  result <- estimate_genetic_sd(curves, method = "both")$curve
  conditional <- result[result$method == "conditional", ]
  marginal <- result[result$method == "marginal", ]

  # Within-background variances are 1 and 4; sqrt(mean(c(1, 4))).
  expect_equal(conditional$genetic_sd, rep(sqrt(2.5), 2), tolerance = 1e-12)
  # Marginal genotype means differ by 3, with equal weights: SD = 1.5.
  expect_equal(marginal$genetic_sd, rep(1.5, 2), tolerance = 1e-12)
})

test_that("selected-marker refit returns standardized curves without mutating scan", {
  set.seed(2026)
  n <- 10L
  time <- seq(1, 5)
  sample_ids <- paste0("id", seq_len(n))
  genotype <- rep(c(0, 1), length.out = n)
  geno <- matrix(
    genotype,
    nrow = 1L,
    dimnames = list("lead", sample_ids)
  )
  K <- diag(n)
  dimnames(K) <- list(sample_ids, sample_ids)
  theta <- c(A = 1.1, K = 0.8, T0 = 3)
  pheno <- vapply(seq_len(n), function(i) {
    logistic_mu(theta + c(0.12 * genotype[i], 0.03 * genotype[i], 0), time) +
      stats::rnorm(length(time), sd = 0.005)
  }, numeric(length(time)))
  colnames(pheno) <- sample_ids

  fit <- fit_mixfunmap(
    pheno, time, K = K, geno = geno, mean = mean_logistic(),
    max_outer = 2, max_reml_optim = 4, verbose = FALSE
  )
  scan <- scan_mixfunmap(
    fit, geno = geno, cores = 1, max_outer_snp = 2, tol_theta = 1
  )
  scan_before <- serialize(scan, NULL)
  curves <- estimate_genotype_curves(
    scan, geno = geno, hardcall = geno, snp = "lead",
    background = "refit", max_outer_snp = 2, tol_theta = 1
  )

  expect_identical(serialize(scan, NULL), scan_before)
  expect_s3_class(curves, "mixfunmap_genotype_curves")
  expect_equal(unique(curves$curves$genotype), c(0, 1))
  expect_equal(nrow(curves$individual_curves), n * length(time) * 2L)
  expect_true(isTRUE(curves$diagnostics$refit_usable))
  expect_true(all(is.finite(curves$curves$fitted)))
  expect_true(all(estimate_genetic_sd(curves)$curve$genetic_sd >= 0))
})

test_that("genotype-curve input validation rejects unsupported inputs", {
  fake_fit <- list(
    pheno = matrix(1, 2, 2, dimnames = list(NULL, c("a", "b"))),
    theta = matrix(1, 2, 3),
    t = 1:2,
    sample_ids = c("a", "b"),
    mean = mean_logistic()
  )
  fake_scan <- list(
    fit_null = fake_fit,
    beta = matrix(
      c(0, 0, 0, 1), nrow = 1,
      dimnames = list("m1", c("betaA", "betaK", "betaT0", "pval"))
    )
  )
  geno <- matrix(c(0, 1), 1, dimnames = list("m1", c("a", "b")))
  expect_error(
    estimate_genotype_curves(fake_scan, geno, snp = "missing"),
    "not found"
  )
  expect_error(
    estimate_genotype_curves(fake_scan, geno[, "a", drop = FALSE]),
    "missing fitted samples"
  )
  expect_error(estimate_genetic_sd(list()), "must be returned")
})

test_that("prediction index does not change parameter clipping", {
  set.seed(2030)
  n <- 10L
  time <- 1:5
  sample_ids <- paste0("id", seq_len(n))
  genotype <- rep(c(0, 1), length.out = n)
  geno <- matrix(
    genotype, nrow = 1L,
    dimnames = list("lead", sample_ids)
  )
  K <- diag(n)
  dimnames(K) <- list(sample_ids, sample_ids)
  theta <- c(A = 1.1, K = 0.8, T0 = 3)
  pheno <- vapply(seq_len(n), function(i) {
    logistic_mu(theta + c(0.1 * genotype[i], 0, 0), time)
  }, numeric(length(time)))
  colnames(pheno) <- sample_ids

  fit <- fit_mixfunmap(
    pheno, time, K = K, geno = geno, mean = mean_logistic(),
    max_outer = 2, max_reml_optim = 4, verbose = FALSE
  )
  scan <- scan_mixfunmap(
    fit, geno = geno, cores = 1, max_outer_snp = 2, tol_theta = 1
  )
  one_point <- estimate_genotype_curves(
    scan, geno = geno, snp = "lead", index = 0,
    background = "null_centered", retain_individual = FALSE
  )
  full_grid <- estimate_genotype_curves(
    scan, geno = geno, snp = "lead", index = c(0, time),
    background = "null_centered", retain_individual = FALSE
  )
  expected <- full_grid$curves[full_grid$curves$index == 0, ]
  expected <- expected[match(one_point$curves$genotype, expected$genotype), ]
  expect_equal(one_point$curves$fitted, expected$fitted, tolerance = 1e-12)
})

test_that("unconverged selected-marker refits cannot pass silently", {
  set.seed(2031)
  n <- 10L
  time <- 1:5
  sample_ids <- paste0("id", seq_len(n))
  genotype <- rep(c(0, 1), length.out = n)
  geno <- matrix(
    genotype, nrow = 1L,
    dimnames = list("lead", sample_ids)
  )
  K <- diag(n)
  dimnames(K) <- list(sample_ids, sample_ids)
  theta <- c(A = 1.1, K = 0.8, T0 = 3)
  pheno <- vapply(seq_len(n), function(i) {
    logistic_mu(theta + c(0.1 * genotype[i], 0, 0), time)
  }, numeric(length(time)))
  colnames(pheno) <- sample_ids

  fit <- fit_mixfunmap(
    pheno, time, K = K, geno = geno, mean = mean_logistic(),
    max_outer = 2, max_reml_optim = 4, verbose = FALSE
  )
  scan <- scan_mixfunmap(
    fit, geno = geno, cores = 1, max_outer_snp = 2, tol_theta = 1
  )
  expect_error(
    estimate_genotype_curves(
      scan, geno = geno, snp = "lead", background = "refit",
      max_outer_snp = 1L, tol_theta = 1e-16
    ),
    "did not satisfy the outer convergence criterion"
  )
  expect_warning(
    relaxed <- estimate_genotype_curves(
      scan, geno = geno, snp = "lead", background = "refit",
      max_outer_snp = 1L, tol_theta = 1e-16,
      require_converged = FALSE
    ),
    "did not satisfy the outer convergence criterion"
  )
  expect_false(relaxed$diagnostics$refit_converged)
})
