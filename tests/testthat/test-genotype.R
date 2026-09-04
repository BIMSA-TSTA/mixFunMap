test_that("kinship_vanraden returns a finite symmetric sample kinship matrix", {
  geno <- matrix(c(
    0, 1, 1, 0,
    1, 0, 1, 0,
    0, 0, 1, 1
  ), nrow = 3, byrow = TRUE)
  geno[1, 1] <- NA_real_

  K <- kinship_vanraden(geno)
  expect_equal(dim(K), c(4L, 4L))
  expect_equal(K, t(K), tolerance = 1e-8)
  expect_true(all(is.finite(K)))
  expect_equal(mean(diag(K)), 1, tolerance = 1e-8)
})

test_that("stabilize_kinship symmetrizes and scales a matrix", {
  K <- matrix(c(1, 0.3, 0.1, 2), 2, 2)
  observed <- stabilize_kinship(K)
  expect_equal(observed, t(observed), tolerance = 0)
  expect_equal(mean(diag(observed)), 1, tolerance = 1e-12)
  expect_true(all(eigen(observed, symmetric = TRUE, only.values = TRUE)$values > 0))
})
