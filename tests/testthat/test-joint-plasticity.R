test_that("joint logistic mean and Jacobian use stacked observations", {
  time <- seq(0, 8, length.out = 9)
  stacked_time <- c(time, time)
  theta <- c(2.1, 0.6, 3.5, 2.8, 0.45, 4.2)
  mean_fun <- mixFunMap:::make_logistic_joint_mean(theta)
  J <- mean_fun$jac(theta, stacked_time)
  eps <- 1e-6
  J_numeric <- sapply(seq_along(theta), function(j) {
    up <- down <- theta
    up[j] <- up[j] + eps
    down[j] <- down[j] - eps
    (mean_fun$mu(up, stacked_time) - mean_fun$mu(down, stacked_time)) / (2 * eps)
  })

  expect_equal(dim(J), c(2 * length(time), 6L))
  expect_equal(unname(J), unname(J_numeric), tolerance = 1e-4)
  expect_equal(unname(J[seq_along(time), 4:6]), matrix(0, length(time), 3L))
  expect_equal(unname(J[length(time) + seq_along(time), 1:3]),
               matrix(0, length(time), 3L))
})

test_that("joint SAD covariance supports manuscript independent and correlated forms", {
  n_time <- 6L
  phi <- 0.8
  gamma <- c(0.2, 0.35)
  rho <- 0.45
  S <- sad1_base(phi, n_time, phi_upper = 0.999)

  independent <- mixFunMap:::make_resid_sigma(
    phi, gamma, 2L * n_time,
    list(kind = "sad1_shared_phi_separate_gamma", n_time_env = n_time)
  )
  correlated <- mixFunMap:::make_resid_sigma(
    phi, gamma, 2L * n_time,
    list(kind = "sad1_shared_phi_separate_gamma_correlated",
         n_time_env = n_time, rho_upper = 0.95),
    resid_rho = rho
  )

  expect_equal(independent[seq_len(n_time), n_time + seq_len(n_time)],
               matrix(0, n_time, n_time))
  expect_equal(correlated[seq_len(n_time), n_time + seq_len(n_time)],
               rho * gamma[1] * gamma[2] * S)
  expect_true(all(eigen(correlated, symmetric = TRUE,
                        only.values = TRUE)$values > 0))
})

test_that("fixed phi one is the positive-definite random-walk SAD limit", {
  n_time <- 8L
  expected <- outer(seq_len(n_time), seq_len(n_time), pmin)
  S <- sad1_base(1, n_time, phi_upper = 1)
  expect_equal(S, expected, tolerance = 1e-12)
  expect_true(all(eigen(S, symmetric = TRUE, only.values = TRUE)$values > 0))

  fit <- list(
    phi = 1,
    gamma = c(0.2, 0.3),
    tau2 = rep(0.4, 6L),
    tau2_lower = rep(1e-6, 6L),
    tau2_upper = rep(50, 6L),
    resid_cov = list(phi_upper = 1, fixed_phi = 1, rho_upper = 0.95),
    resid_rho = 0
  )
  expect_false(mixFunMap:::joint_variance_boundary(fit))
  fit$resid_cov$fixed_phi <- NULL
  expect_true(mixFunMap:::joint_variance_boundary(fit))
})

test_that("joint genotype validation distinguishes binary calls and dosages", {
  dosage <- c(0, 0.2, 0.5, 0.8, 1)
  expect_match(
    mixFunMap:::joint_genotype_failure(dosage, genetic_model = "binary"),
    "exact 0/1"
  )
  expect_null(mixFunMap:::joint_genotype_failure(dosage, genetic_model = "additive"))
  expect_match(
    mixFunMap:::joint_genotype_failure(c(0, 1.01), genetic_model = "additive"),
    "\\[0, 1\\]"
  )
})

test_that("joint public interface is restricted to manuscript choices", {
  expect_identical(eval(formals(fit_mixfunmap_joint)$cov_model),
                   c("correlated", "independent"))
  expect_identical(formals(fit_mixfunmap_joint)$kinship_cov, "diagonal")
  y <- matrix(rep(logistic_mu(c(2, 0.7, 2), 0:4), 6), 5, 6)
  colnames(y) <- paste0("id", seq_len(ncol(y)))
  K <- diag(6)
  dimnames(K) <- list(colnames(y), colnames(y))
  expect_error(
    fit_mixfunmap_joint(y, y, 0:4, K = K, kinship_cov = "paired_environment",
                        verbose = FALSE),
    "only kinship_cov"
  )

  custom_named_logistic <- mean_custom(
    logistic_mu, logistic_jac, init = c(A = 2, K = 0.7, T0 = 2),
    par_names = c("A", "K", "T0"), name = "logistic"
  )
  expect_error(
    fit_mixfunmap_joint(y, y, 0:4, K = K, mean = custom_named_logistic,
                        verbose = FALSE),
    "built-in"
  )
})
