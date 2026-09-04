test_that("prepare_mixfunmap_inputs aligns all inputs by sample ID and audits drops", {
  index <- c(1, 2)
  pheno <- matrix(
    seq_len(6),
    nrow = 2,
    dimnames = list(NULL, c("s3", "s1", "s2"))
  )
  geno <- matrix(
    seq_len(6),
    nrow = 2,
    dimnames = list(c("m1", "m2"), c("s2", "s4", "s1"))
  )
  Q <- matrix(
    c(0, 1, 0),
    ncol = 1,
    dimnames = list(c("s4", "s1", "s2"), "Q1")
  )
  K <- diag(3)
  dimnames(K) <- list(c("s1", "s2", "s4"), c("s1", "s2", "s4"))
  K <- K[, c("s4", "s1", "s2")]

  prepared <- prepare_mixfunmap_inputs(
    pheno = pheno,
    geno = geno,
    Q = Q,
    K = K,
    index = index,
    min_samples = 2
  )

  expect_s3_class(prepared, "mixfunmap_inputs")
  expect_identical(prepared$sample_ids, c("s1", "s2"))
  expect_identical(colnames(prepared$pheno), c("s1", "s2"))
  expect_identical(colnames(prepared$geno), c("s1", "s2"))
  expect_identical(rownames(prepared$Q), c("s1", "s2"))
  expect_identical(rownames(prepared$K), c("s1", "s2"))
  expect_identical(colnames(prepared$K), c("s1", "s2"))
  expect_true(all(c("sample_id", "in_pheno", "in_geno", "in_Q", "in_K", "retained", "drop_reason") %in% names(prepared$sample_audit)))
  expect_false(prepared$sample_audit$retained[prepared$sample_audit$sample_id == "s3"])
  expect_match(prepared$sample_audit$drop_reason[prepared$sample_audit$sample_id == "s3"], "missing_from")
})

test_that("high-level input preparation rejects positional or ambiguous matching", {
  index <- c(1, 2)
  pheno <- matrix(seq_len(6), nrow = 2)
  geno <- matrix(seq_len(6), nrow = 2, dimnames = list(c("m1", "m2"), c("s1", "s2", "s3")))
  K <- diag(3)
  dimnames(K) <- list(c("s1", "s2", "s3"), c("s1", "s2", "s3"))

  expect_error(
    prepare_mixfunmap_inputs(pheno, geno, K = K, index = index),
    "pheno must have sample IDs"
  )

  colnames(pheno) <- c("s1", "s1", "s3")
  expect_error(
    prepare_mixfunmap_inputs(pheno, geno, K = K, index = index),
    "must be unique"
  )
})

test_that("genotype scanning reorders columns by fitted sample IDs and rejects missing samples", {
  fit <- list(sample_ids = c("s2", "s1"))
  geno <- matrix(
    seq_len(6),
    nrow = 2,
    dimnames = list(c("m1", "m2"), c("s1", "extra", "s2"))
  )

  aligned <- mixFunMap:::align_genotype_to_fit(geno, fit)
  expect_identical(colnames(aligned), c("s2", "s1"))
  expect_error(
    mixFunMap:::align_genotype_to_fit(geno[, c("s1", "extra"), drop = FALSE], fit),
    "missing samples"
  )
})
