test_that("C++ solvers agree with the R dense solver on a small problem", {
  set.seed(101)
  time <- seq(1, 6, length.out = 6)
  geno <- matrix(c(
    0, 0, 1, 1, 0, 1, 0, 1,
    0, 1, 0, 1, 0, 1, 0, 1,
    1, 1, 0, 0, 1, 0, 1, 0
  ), nrow = 3, byrow = TRUE)
  K <- diag(ncol(geno))
  theta <- c(A = 1.1, K = 0.8, T0 = 3.2)
  pheno <- sapply(seq_len(ncol(geno)), function(i) {
    gompertz_mu(theta + c(0.05 * geno[1, i], 0, 0), time) +
      stats::rnorm(length(time), sd = 0.01)
  })

  fit_r <- qkfunmap_null(
    pheno = pheno, t = time, K = K,
    max_outer = 2, max_reml_optim = 5,
    verbose = FALSE, damp_alpha = 0.3,
    solver = "R_dense"
  )
  fit_cpp <- qkfunmap_null(
    pheno = pheno, t = time, K = K,
    max_outer = 2, max_reml_optim = 5,
    verbose = FALSE, damp_alpha = 0.3,
    solver = "cpp_dense"
  )
  fit_h <- qkfunmap_null(
    pheno = pheno, t = time, K = K,
    max_outer = 2, max_reml_optim = 5,
    verbose = FALSE, damp_alpha = 0.3,
    solver = "henderson", reml_engine = "henderson"
  )

  expect_true(fit_r$usable)
  expect_true(fit_cpp$usable)
  expect_true(fit_h$usable)
  expect_equal(fit_cpp$theta, fit_r$theta, tolerance = 1e-8)
  expect_equal(fit_h$theta, fit_r$theta, tolerance = 1e-4)
  expect_equal(fit_h$reml_engine_requested, "henderson")
  expect_equal(fit_h$reml_engine_used, "henderson")
  expect_false(fit_h$reml_fallback)
})

test_that("Henderson REML equals dense REML for p=3 and p=6 covariance models", {
  set.seed(20260901)
  n <- 5L
  n_time <- 4L
  for (p in c(3L, 6L)) {
    A <- matrix(stats::rnorm(n * n), n, n)
    K <- crossprod(A) / n + diag(0.5, n)
    context <- prepare_henderson_kinship(K)
    expect_true(context$ok)

    X <- matrix(stats::rnorm(n * n_time * 2L), n * n_time, 2L)
    Z <- Matrix::bdiag(lapply(seq_len(n), function(i) {
      matrix(stats::rnorm(n_time * p), n_time, p)
    }))
    y <- stats::rnorm(n * n_time)
    tau <- if (p == 3L) rep(1e-6, p) else seq(0.03, 0.08, length.out = p)

    specifications <- list(
      sad1 = list(
        resid_cov = NULL,
        par = c(stats::qlogis(0.55), log(0.18), log(tau))
      ),
      sad1_sum = list(
        resid_cov = list(kind = "sad1_sum"),
        par = c(
          stats::qlogis(0.40), log(0.12),
          stats::qlogis(0.70), log(0.09), log(tau)
        )
      ),
      sad1_shared_sum = list(
        resid_cov = list(kind = "sad1_shared_sum"),
        par = c(stats::qlogis(0.55), log(0.13), log(tau))
      )
    )

    for (spec in specifications) {
      dense <- reml_nll(
        spec$par, y, X, Z, K, n, n_time, p,
        resid_cov = spec$resid_cov, reml_engine = "dense"
      )
      henderson <- reml_nll(
        spec$par, y, X, Z, K, n, n_time, p,
        resid_cov = spec$resid_cov, reml_engine = "henderson",
        henderson_context = context
      )
      expect_equal(henderson, dense, tolerance = 1e-7)
      expect_lte(abs(henderson - dense) / max(1, abs(dense)), 1e-9)
    }
  }
})

test_that("general Henderson coefficient solver supports summed SAD covariance", {
  set.seed(20260902)
  n <- 6L
  n_time <- 4L
  p <- 6L
  K <- diag(n)
  X <- matrix(stats::rnorm(n * n_time * 2L), n * n_time, 2L)
  Z <- Matrix::bdiag(lapply(seq_len(n), function(i) {
    matrix(stats::rnorm(n_time * p), n_time, p)
  }))
  y <- stats::rnorm(n * n_time)
  tau2 <- seq(0.02, 0.07, length.out = p)
  phi <- c(0.4, 0.7)
  gamma <- c(0.12, 0.08)
  resid_cov <- list(kind = "sad1_sum")

  dense <- solve_lmm_R_dense(y, X, Z, K, phi, gamma, tau2, n_time, resid_cov)
  henderson <- solve_lmm(y, X, Z, K, phi, gamma, tau2, n_time,
                         solver = "henderson", fallback = FALSE,
                         resid_cov = resid_cov)
  expect_true(dense$ok)
  expect_true(henderson$ok)
  expect_equal(henderson$b_hat, dense$b_hat, tolerance = 1e-7)
  expect_equal(as.numeric(henderson$u_hat), as.numeric(dense$u_hat), tolerance = 1e-7)
  expect_equal(henderson$ml_nll, dense$ml_nll, tolerance = 1e-7)
})

test_that("high-level engine selects REML consistently", {
  set.seed(20260903)
  index <- seq_len(4)
  ids <- paste0("id", seq_len(6))
  pheno <- sapply(seq_along(ids), function(i) {
    gompertz_mu(c(1.1, 0.2, 3), index) + stats::rnorm(4, sd = 0.01)
  })
  colnames(pheno) <- ids
  K <- diag(6)
  dimnames(K) <- list(ids, ids)

  fit_auto <- fit_mixfunmap(
    pheno, index, K = K, mean = mean_gompertz(), engine = "auto",
    max_outer = 1, max_reml_optim = 2, verbose = FALSE
  )
  fit_h <- fit_mixfunmap(
    pheno, index, K = K, mean = mean_gompertz(), engine = "henderson",
    max_outer = 1, max_reml_optim = 2, verbose = FALSE
  )
  fit_d <- fit_mixfunmap(
    pheno, index, K = K, mean = mean_gompertz(), engine = "dense",
    max_outer = 1, max_reml_optim = 2, verbose = FALSE
  )
  expect_equal(fit_auto$reml_engine_requested, "henderson")
  expect_equal(fit_auto$reml_engine_used, "henderson")
  expect_equal(fit_h$reml_engine_requested, "henderson")
  expect_equal(fit_h$reml_engine_used, "henderson")
  expect_equal(fit_d$reml_engine_requested, "dense")
  expect_equal(fit_d$reml_engine_used, "dense")
})

test_that("invalid Henderson setup falls back to one dense engine for the fit", {
  set.seed(20260904)
  index <- seq_len(4)
  pheno <- sapply(seq_len(6), function(i) {
    gompertz_mu(c(1.1, 0.2, 3), index) + stats::rnorm(4, sd = 0.01)
  })
  K <- diag(6)
  testthat::local_mocked_bindings(
    prepare_henderson_kinship = function(K) {
      list(ok = FALSE, Kinv = NULL, logdetK = NA_real_,
           error_message = "intentional validation failure")
    },
    .package = "mixFunMap"
  )
  fit <- qkfunmap_null(
    pheno, index, K = K, max_outer = 1, max_reml_optim = 2,
    solver = "henderson", reml_engine = "henderson", verbose = FALSE
  )
  expect_true(fit$usable)
  expect_true(fit$reml_fallback)
  expect_equal(fit$reml_engine_requested, "henderson")
  expect_equal(fit$reml_engine_used, "dense")
  expect_equal(fit$solver, "cpp_dense")
  expect_match(fit$reml_fallback_reason, "intentional validation failure")
})
