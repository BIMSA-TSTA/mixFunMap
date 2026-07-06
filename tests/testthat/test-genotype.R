test_that("snp_process supports direct import without preprocessing", {
  raw <- data.frame(
    s1 = c(0, 1),
    s2 = c(1, 0),
    s3 = c(1, 1),
    check.names = FALSE
  )

  out <- snp_process(raw, mode = "direct", maf_threshold = NULL)
  expect_equal(dim(out), c(2L, 3L))
  expect_equal(unname(out), as.matrix(raw))
})

test_that("snp_process supports ref/alt conversion to 0/1", {
  raw <- data.frame(
    Position = c(101, 202),
    Ref = c("A", "G"),
    s1 = c("A", "T"),
    s2 = c("T", "G"),
    s3 = c("A", "G"),
    check.names = FALSE
  )

  out <- snp_process(raw, mode = "ref_alt", maf_threshold = NULL)
  expect_equal(rownames(out), c("101", "202"))
  expect_equal(unname(out), matrix(c(0, 1, 0, 1, 0, 0), nrow = 2, byrow = TRUE))
})

test_that("snp_process supports 012 additive coding", {
  raw <- data.frame(
    id = c("m1", "m2"),
    s1 = c(0, 2),
    s2 = c(1, 2),
    s3 = c(2, 0),
    check.names = FALSE
  )

  out <- snp_process(raw, mode = "012", marker_col = "id", maf_threshold = NULL)
  expect_equal(rownames(out), c("m1", "m2"))
  expect_equal(unname(out), as.matrix(raw[, -1]))
})

test_that("kinship_vanraden returns a symmetric sample kinship matrix", {
  geno <- matrix(c(
    0, 1, 1, 0,
    1, 0, 1, 0,
    0, 0, 1, 1
  ), nrow = 3, byrow = TRUE)

  K <- kinship_vanraden(geno)
  expect_equal(dim(K), c(4L, 4L))
  expect_equal(K, t(K), tolerance = 1e-8)
  expect_true(all(is.finite(K)))
})
