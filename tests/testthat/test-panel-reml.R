test_that("block REML agrees with the reference across panel boundaries", {
  old <- Sys.getenv("MIXFUNMAP_PANEL_CHOL", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("MIXFUNMAP_PANEL_CHOL") else
    Sys.setenv(MIXFUNMAP_PANEL_CHOL = old), add = TRUE)
  for (n in c(84L, 85L, 107L, 85L, 12L)) {
    p <- 3L
    id <- seq_len(p*n)
    u <- sin(seq_len(n))
    ki <- diag(n) + tcrossprod(u)/n
    x <- cbind(1, cos(id), sin(id), id/length(id))
    z <- Matrix::sparseMatrix(i = id, j = id, x = 1 + sin(id/10)/2)
    sig <- diag(p) + 0.1
    for (g in list(diag(c(2, 0.01, 5)), diag(p) + 0.08)) {
      a <- list(sin(id/6), x, z, ki, -log1p(sum(u^2)/n), g, sig)
      Sys.setenv(MIXFUNMAP_PANEL_CHOL = "0")
      ref <- do.call(reml_nll_henderson_gpar_cpp, a)
      disabled <- do.call(reml_henderson_block_cpp, a)
      Sys.unsetenv("MIXFUNMAP_PANEL_CHOL")
      fast <- do.call(reml_henderson_block_cpp, a)
      expect_lt(abs(ref), 1e29)
      expect_equal(fast, ref, tolerance = 1e-12)
      expect_equal(fast, disabled, tolerance = 1e-12)
      bad <- a
      bad[[4]] <- -1000 * diag(n)
      expect_identical(do.call(reml_henderson_block_cpp, bad), 1e30)
      expect_identical(do.call(reml_henderson_block_cpp, a), fast)
    }
  }
})
