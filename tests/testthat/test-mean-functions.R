test_that("logistic_jac agrees with finite differences", {
  theta <- c(A = 1.4, K = 0.7, T0 = 3.2)
  time <- seq(1, 6, length.out = 7)
  eps <- 1e-6

  mu <- logistic_mu(theta, time)
  expect_length(mu, length(time))
  expect_true(all(is.finite(mu)))

  J <- logistic_jac(theta, time)
  J_num <- sapply(seq_along(theta), function(j) {
    up <- theta
    dn <- theta
    up[j] <- up[j] + eps
    dn[j] <- dn[j] - eps
    (logistic_mu(up, time) - logistic_mu(dn, time)) / (2 * eps)
  })

  expect_equal(unname(J), unname(J_num), tolerance = 1e-4)
})

test_that("mean-function constructors expose the common interface", {
  g <- mean_gompertz()
  l <- mean_logistic()

  for (mf in list(g, l)) {
    expect_s3_class(mf, "mixfunmap_mean")
    expect_true(all(c("name", "npar", "par_names", "mu", "jac", "init", "clip") %in% names(mf)))
    expect_equal(length(mf$par_names), mf$npar)
    expect_true(is.function(mf$mu))
    expect_true(is.function(mf$jac))
    expect_true(is.function(mf$init))
  }
})

test_that("custom mean constructor validates and resolves a general contract", {
  index <- 0:4
  pheno <- matrix(rep(1 + 2 * index, 4), nrow = length(index))
  mf <- mean_custom(
    mu = function(theta, index) theta[1] + theta[2] * index,
    jac = function(theta, index) cbind(B0 = 1, B1 = index),
    init = c(B0 = 1, B1 = 2),
    par_names = c("B0", "B1"),
    name = "linear"
  )

  expect_s3_class(mf, "mixfunmap_mean")
  expect_identical(mf$family, "custom")
  expect_null(mf$builtin_id)
  expect_identical(resolve_mean_fun(mf, pheno, index)$par_names, c("B0", "B1"))
  expect_identical(as_mean_fun()$name, "logistic")

  expect_error(
    mean_custom(function(theta, index) index, function(theta, index) matrix(1),
                init = 1, par_names = "not valid"),
    "syntactically valid"
  )
  bad_mu <- mean_custom(
    function(theta, index) 1,
    function(theta, index) matrix(1, length(index), 1),
    init = 1,
    par_names = "B0"
  )
  expect_error(resolve_mean_fun(bad_mu, pheno, index), "one finite numeric value")
  bad_jac <- mean_custom(
    function(theta, index) rep(theta, length(index)),
    function(theta, index) matrix(1, 1, 1),
    init = 1,
    par_names = "B0"
  )
  expect_error(resolve_mean_fun(bad_jac, pheno, index), "length.index.")
})

test_that("a custom module named gompertz never activates the built-in path", {
  index <- 0:3
  mf <- mean_custom(
    mu = function(theta, index) theta[1] + theta[2] * index,
    jac = function(theta, index) cbind(B0 = 1, B1 = index),
    init = c(1, 2),
    par_names = c("B0", "B1"),
    name = "gompertz"
  )
  theta <- rbind(c(1, 2), c(2, 3))
  expected <- vapply(seq_len(nrow(theta)), function(i) mf$mu(theta[i, ], index),
                     numeric(length(index)))
  expect_equal(mixFunMap:::predict_curve_matrix(theta, index, mf), expected)
})
