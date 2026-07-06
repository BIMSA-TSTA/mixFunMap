if (requireNamespace("testthat", quietly = TRUE)) {
  library(testthat)
  library(mixFunMap)
  test_check("mixFunMap")
} else {
  message("testthat is not installed; skipping testthat suite.")
}
