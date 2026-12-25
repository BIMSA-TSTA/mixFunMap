test_that("finite-difference capacity follows the fit and the worker budget", {
  old <- options(mixFunMap.reml_workers = 8L, mixFunMap.reml_cluster = NULL)
  on.exit(options(old), add = TRUE)
  expect_identical(new_reml_scope(100L, 2L)$width, 5L)
  expect_identical(new_reml_scope(100L, 5L)$width, 6L)
  expect_identical(new_reml_scope(79L, 5L)$width, 0L)
  for (limit in 2:14) {
    options(mixFunMap.reml_workers = limit)
    s <- new_reml_scope(100L, 5L)
    expect_true(s$width <= min(limit, 11L))
    expect_equal(ceiling(c(10, 11) / s$width), ceiling(c(10, 11) / limit))
    expect_null(s$pool)
  }
  borrowed <- structure(vector("list", 9L), class = "cluster")
  options(mixFunMap.reml_cluster = borrowed, mixFunMap.reml_workers = 1L)
  expect_identical(new_reml_scope(100L, 5L)$width, 9L)
  expect_identical(new_reml_scope(100L, 2L)$width, 5L)
})

test_that("REML packets retain order, including missing speculative values", {
  points <- .reml_points(rep(0, 5L), rep(-1, 5L), rep(1, 5L), rep(.001, 5L))
  points[5L] <- list(NULL)
  for (w in c(2L, 5L, 6L, 10L)) {
    packets <- .reml_packets(points, w)
    expect_length(packets, w)
    expect_identical(do.call(c, packets), points)
    expect_equal(max(lengths(packets)), ceiling(length(points) / w))
  }
})

test_that("only the working matrices change in an incremental worker update", {
  ii <- seq_len(12L)
  args <- list(ytil = sin(ii), Xstar = matrix(1, 12L, 1L),
               Zstar = Matrix::sparseMatrix(i = ii, j = ii, x = rep(1, 12L)),
               K = NULL, n_time = 3L, reml_engine = "henderson",
               henderson_context = prepare_henderson_kinship(diag(4L)))
  keys <- c(basename(tempfile("reml-a-")), basename(tempfile("reml-b-")))
  on.exit(for (k in keys) .reml_forget(k), add = TRUE)
  for (name in c("reml_nll", "fixed_tau_reml_nll")) {
    fn <- get(name, envir = asNamespace("mixFunMap"), inherits = FALSE)
    if (name == "reml_nll") {
      par <- c(0, log(.3), log(c(.1, .2, .3)))
      initial <- c(args, list(n = 4L, p = 3L))
    } else {
      par <- c(0, log(.3))
      initial <- c(args, list(tau2 = c(.1, .2, .3)))
    }
    next_args <- initial
    next_args$ytil <- cos(ii)
    next_args$Xstar[1L, 1L] <- .9
    next_args$Zstar <- 1.4 * initial$Zstar
    static <- .reml_static_args(name, initial)
    expect_identical(.reml_static_args(name, next_args), static)
    changed <- next_args
    changed$henderson_context$Kinv[1L, 1L] <- 1 + .Machine$double.eps
    expect_false(identical(.reml_static_args(name, changed), static, num.eq = FALSE))
    for (k in keys) .reml_register(k, 1L, name, initial)
    delta <- next_args[c("ytil", "Xstar", "Zstar")]
    .reml_update(keys[1L], 1L, 2L, delta)
    expect_error(.reml_update(keys[1L], 1L, 3L, delta), "Stale")
    expect_error(.reml_update(keys[1L], 2L, 3L, delta[-1L]), "Stale")
    expect_error(.reml_worker_value(par, keys[1L], 1L), "Stale")
    expect_true(identical(.reml_worker_value(par, keys[2L], 1L),
                          do.call(fn, c(list(par), initial)), num.eq = FALSE))
    points <- list(par, par + .001)
    target <- lapply(points, function(x) do.call(fn, c(list(x), next_args)))
    expect_true(all(vapply(target, .reml_success, logical(1))))
    expect_true(identical(.reml_worker_packet(points, keys[1L], 2L),
                          target, num.eq = FALSE))
  }
})
