test_that("lop_basis returns expected dimensions and low-order terms", {
  index <- seq(0, 10, length.out = 5)
  B <- lop_basis(index, degree = 3)
  expect_equal(dim(B), c(length(index), 4L))
  expect_equal(colnames(B), paste0("L", 0:3))
  expect_true(all(abs(B[, 1] - 1) < 1e-12))
  expect_equal(unname(B[1, 2]), -1)
  expect_equal(unname(B[nrow(B), 2]), 1)
})

test_that("mean_lop resolves automatic degree selection on a mean curve", {
  index <- seq(0, 1, length.out = 8)
  B <- lop_basis(index, degree = 2)
  y <- as.numeric(B %*% c(1, 0.5, -0.2))
  pheno <- sapply(seq_len(6), function(i) y)

  mf <- resolve_mean_fun(
    mean_lop(degree = "auto", degree_candidates = 0:4),
    pheno = pheno,
    index = index
  )
  expect_s3_class(mf, "mixfunmap_mean")
  expect_equal(mf$name, "lop")
  expect_true(mf$degree %in% 0:4)
  expect_equal(mf$npar, mf$degree + 1L)
  expect_true(is.data.frame(mf$model_selection))
  expect_true(any(mf$model_selection$selected))
})
