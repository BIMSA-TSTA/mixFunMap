test_that("common-design REML and scores agree with dense error-contrast calculations", {
  set.seed(542)
  time <- c(0, 1, 2, 5, 7, 9)
  n <- 11L
  Y <- matrix(rnorm(n * length(time)), ncol = n)
  X <- cbind(1, rnorm(n), rnorm(n))
  B <- lop_basis(time, 2L)
  K <- stabilize_kinship(crossprod(matrix(rnorm(n * n), n)))
  ctx <- residual_fast_context(Y, B, X, K)
  F <- kronecker(X, B)
  tau2 <- c(0.2, 0.7, 0.4)
  rdf <- length(Y) - ncol(F)
  custom <- residual_custom(
    "custom", function(par, time) {
      par[1] * exp(-abs(outer(time, time, "-")) * par[2]) + diag(0.2, length(time))
    },
    start = c(0.6, 0.2), lower = c(0.1, 0.01), upper = c(10, 5)
  )
  mods <- list(residual_iid(), residual_cs(), residual_ar1(), residual_sad1(), custom)
  specs <- lapply(mods, prepare_residual, index = time, y = Y)
  joint <- lapply(list(residual_ar1(), residual_sad1(fixed_one = TRUE), custom),
                  prepare_joint_residual, index = time[c(1, 3, 4)],
                  y1 = Y[1:3, ], y2 = Y[4:6, ], cov_model = "correlated")
  for (spec in c(specs, joint)) {
    dense <- function(x) {
      R <- residual_matrix(spec, x[-(1:3)])
      V <- kronecker(K, B %*% diag(exp(x[1:3])) %*% t(B)) +
        kronecker(diag(n), R)
      white <- forwardsolve(t(chol(V)), cbind(c(Y), F))
      model <- qr(white[, -1])
      0.5 * (rdf * log(2 * pi) + as.numeric(determinant(V)$modulus) +
               2 * sum(log(abs(diag(qr.R(model))))) +
               sum(qr.resid(model, white[, 1])^2))
    }
    x <- c(log(tau2), spec$start)
    R <- residual_matrix(spec, spec$start)
    fast <- residual_fast_eval(ctx, R, tau2, gradient = TRUE)
    expect_equal(residual_fast_nll(ctx, spec, spec$start, tau2), dense(x),
                 tolerance = 1e-10)
    step <- diag(length(x)) * 1e-5
    numeric_grad <- apply(step, 2, function(e) (dense(x + e) - dense(x - e)) / 2e-5)
    score <- residual_fast_score(spec, spec$start, R, fast$dR)
    expect_equal(c(fast$dtau, score), numeric_grad, tolerance = 1e-6)
  }
})

test_that("random-intercept REML recovers closed-form components and counts free parameters", {
  n <- 16L
  time <- 0:4
  Y <- outer(time, seq_len(n), function(t, i) cos(t + 2 * i) + i / 3)
  ids <- paste0("s", seq_len(n))
  colnames(Y) <- ids
  K <- diag(n)
  dimnames(K) <- list(ids, ids)
  ans <- compare_residual_models(Y, time, K = K, mean = mean_lop(0),
                                 candidates = c("iid", "ar1"), criterion = "AIC")
  within <- mean(apply(Y, 2, stats::var))
  between <- stats::var(colMeans(Y)) - within / length(time)
  expect_equal(unname(ans$parameters$iid), within, tolerance = 1e-5)
  expect_equal(unname(ans$tau2$iid), between, tolerance = 1e-5)
  tab <- ans$table
  expect_true(all(tab$converged))
  expect_equal(tab$df, c(2, 3))
  expect_equal(tab$AIC, -2 * tab$logLik + 2 * tab$df)
  expect_equal(tab$BIC, -2 * tab$logLik + log(n) * tab$df)
  expect_equal(tab$delta, tab$AIC - min(tab$AIC))
})
