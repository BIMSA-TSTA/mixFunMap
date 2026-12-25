test_that("the normal API reuses only a safe retry and a matching P3D model", {
  opts <- options(mixFunMap.reuse=TRUE, mixFunMap.reml_workers=1L)
  on.exit(options(opts))
  n <- 16L
  ids <- paste0("p", seq_len(n))
  tt <- seq_len(10L)
  y <- sapply(seq_len(n), function(i)
    logistic_mu(c(1 + .05*cos(i), .65, 5 + sin(i)), tt) + .07*cos(i*tt))
  colnames(y) <- ids
  g <- rbind(a = seq_len(n) %% 2, b = as.numeric(seq_len(n) > 8))
  colnames(g) <- ids
  K <- structure(diag(n) + .1, dimnames=list(ids,ids))
  fit <- function(budget, tol=1e-10, mat=y, inner=100L) fit_mixfunmap(
    mat, tt, K=K, max_outer=budget, max_reml_optim=inner, tol_theta=tol, verbose=FALSE)
  short <- fit(1L)
  expect_false(short$converged)
  long <- fit(3L)
  expect_identical(.reuse_state$last_reml$reused_outer, 1L)
  cold <- fit(3L)
  expect_identical(.reuse_state$last_reml$reused_outer, 0L)
  fields <- setdiff(names(long), c("mean", "timing"))
  expect_true(same_inputs(long[fields],cold[fields]))
  short <- fit(1L)
  unused <- fit(2L, tol=1e-9)
  expect_identical(.reuse_state$last_reml$reused_outer, 0L)
  other <- y
  other[1,1] <- other[1,1] + 1e-8
  unused <- fit(3L, tol=1e-9, mat=other)
  expect_identical(.reuse_state$last_reml$reused_outer, 0L)
  early <- fit(1L,inner=1L)
  unused <- fit(2L)
  expect_identical(.reuse_state$last_reml$reused_outer, 0L)
  for (test in c("p3d_lrt", "wald")) {
    scan <- function(fit, i) scan_mixfunmap(fit, g[i,,drop=FALSE], test=test,
                                              max_outer_snp=2L, tol_theta=.05)
    a <- scan(long,1:2)
    expect_false(.reuse_state$last_scan$hit)
    expect_equal(.reuse_state$last_scan$refreshes,as.integer(test=="p3d_lrt"))
    b <- scan(long,2:1)
    expect_true(.reuse_state$last_scan$hit)
    expect_identical(.reuse_state$last_scan$refreshes,0L)
    options(mixFunMap.reuse=FALSE)
    ref <- scan(long,2:1)
    options(mixFunMap.reuse=TRUE)
    expect_true(same_inputs(b$beta,ref$beta))
    expect_true(same_inputs(b$fit_null,ref$fit_null))
    a <- scan(long,1:2)
    changed <- long
    changed$tau2[1] <- changed$tau2[1]+1e-10
    b <- scan(changed,2:1)
    expect_false(.reuse_state$last_scan$hit)
  }
})
