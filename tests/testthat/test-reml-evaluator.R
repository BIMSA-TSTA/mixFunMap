test_that("predicted finite differences respect bounds and exact bit patterns", {
  x <- c(a = 0, b = 1, c = 0.4)
  steps <- c(1e-5, 1e-5, 0.001)
  pts <- .reml_points(x, rep(0, 3L), rep(1, 3L), steps)
  expect_identical(pts[[1L]], x)
  expect_identical(pts[[3L]], x)
  expect_identical(pts[[4L]], x)
  expect_identical(pts[[5L]][[2L]], 1 - 1e-5)
  expect_identical(pts[[6L]][[3L]], 0.4 + 0.001)
  expect_false(identical(.reml_key(1), .reml_key(1 + .Machine$double.eps)))
  expect_false(identical(.reml_key(0), .reml_key(-0)))
})

test_that("free and fixed variance caches preserve the original objective and optim", {
  n <- 4L
  nt <- 3L
  ii <- seq_len(n * nt)
  args <- list(ytil = sin(ii), Xstar = matrix(1, length(ii), 1L),
               Zstar = Matrix::sparseMatrix(i = ii, j = ii, x = rep(1, length(ii))),
               K = diag(n), n_time = nt, reml_engine = "henderson",
               henderson_context = prepare_henderson_kinship(diag(n)))
  for (fixed in c(FALSE, TRUE)) {
    par <- c(0, log(0.3))
    if (fixed) {
      fn <- fixed_tau_reml_nll
      input <- c(args, list(tau2 = c(0.1, 0.2, 0.3)))
    } else {
      fn <- reml_nll
      input <- c(args, list(n = n, p = 3L))
      par <- c(par, log(c(0.1, 0.2, 0.3)))
    }
    scope <- new_reml_scope(n, length(par))
    objective <- make_reml_objective(scope, fn, input, -4, 4)
    raw_fn <- function(par) do.call(fn, c(list(par), input))
    reference <- raw_fn(par)
    expect_true(is.finite(reference) && reference < 1e29)
    expect_true(identical(objective(par), reference, num.eq = FALSE))
    expect_true(identical(objective(par), reference, num.eq = FALSE))
    expect_equal(scope$objective_hits, 1L)
    solve <- function(f) stats::optim(par, f, method = "L-BFGS-B",
                                     lower = -4, upper = 4, control = list(maxit = 2L))
    expect_true(identical(solve(objective), solve(raw_fn), num.eq = FALSE))
    input$ytil <- 2 * input$ytil
    next_objective <- make_reml_objective(scope, fn, input, -4, 4)
    expect_false(identical(reference, raw_fn(par)))
    expect_true(identical(next_objective(par), raw_fn(par), num.eq = FALSE))
    expect_true(identical(objective(par), reference, num.eq = FALSE))
    close_reml_scope(scope)
    close_reml_scope(scope)
    expect_true(scope$closed)
  }
})

test_that("failed trials and callbacks are never reused", {
  scope <- new_reml_scope(4L, 2L)
  args <- list(reml_engine = "henderson", henderson_context = list(ok = FALSE))
  bad <- make_reml_objective(scope, fixed_tau_reml_nll, args, -4, 4)
  expect_equal(bad(c(0, 0)), 1e30)
  expect_equal(bad(c(0, 0)), 1e30)
  expect_equal(scope$objective_hits, 0L)
  count <- 0L
  callback <- function(par, resid_cov) {
    count <<- count + 1L
    sum(par)
  }
  custom <- make_reml_objective(scope, callback,
                list(resid_cov = list(temporal = list(kind = "custom"))), -4, 4)
  custom(c(1, 2))
  custom(c(1, 2))
  expect_identical(count, 2L)
  close_reml_scope(scope)
})

test_that("cluster selection is lazy and worker payloads cannot cross generations", {
  old <- options(mixFunMap.reml_workers = 16L, mixFunMap.reml_cluster = NULL)
  on.exit(options(old), add = TRUE)
  scope <- new_reml_scope(100L, 2L)
  expect_identical(scope$width, 5L)
  expect_null(scope$pool)
  close_reml_scope(scope)
  key <- basename(tempfile("reml-test-"))
  on.exit(.reml_forget(key), add = TRUE)
  args <- list(reml_engine = "henderson", henderson_context = list(ok = FALSE))
  .reml_register(key, 1L, "fixed_tau_reml_nll", args)
  expect_equal(.reml_worker_value(c(0, 0), key, 1L), 1e30)
  .reml_register(key, 2L, "fixed_tau_reml_nll", args)
  expect_error(.reml_worker_value(c(0, 0), key, 1L), "Stale")
  .reml_forget(key)
  expect_false(exists(key, envir = .reml_jobs, inherits = FALSE))
})
