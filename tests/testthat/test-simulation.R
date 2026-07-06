test_that("simulate_genotype returns package-compatible dimensions", {
  sim_g <- simulate_genotype(n = 12, m = 20, structure = TRUE, q = 2, seed = 1)
  expect_equal(dim(sim_g$geno), c(20L, 12L))
  expect_equal(nrow(sim_g$Q), 12L)
  expect_true(all(sim_g$geno %in% c(0, 1)))
})

test_that("simulate_gompertz_qtl returns pheno, geno, Q, K, and SNR metadata", {
  sim <- simulate_gompertz_qtl(n = 12, m = 20, time = seq(1, 6), target_snr = 2, seed = 2)
  expect_equal(dim(sim$pheno), c(6L, 12L))
  expect_equal(dim(sim$geno), c(20L, 12L))
  expect_equal(dim(sim$K), c(12L, 12L))
  expect_true(sim$qtl >= 1 && sim$qtl <= 20)
  expect_equal(sim$varpar$observed_snr, 2)
})

test_that("simulation once and evaluation produce usable metrics", {
  sim <- simulate_gompertz_qtl(
    n = 10,
    m = 8,
    time = seq(1, 5),
    qtl_effect = c(A = 0.18, um = 0, lam = 0),
    target_snr = 4,
    structure = FALSE,
    seed = 3
  )

  run <- run_simulation_once(
    sim,
    model = "QK",
    max_outer_null = 2,
    max_outer_snp = 1,
    verbose = FALSE
  )
  ev <- evaluate_scan_once(
    run$scan,
    qtl = sim$qtl,
    effect = sim$effect,
    top_k = 5,
    sim = sim,
    genotype_fit = TRUE,
    max_outer_genotype = 1
  )

  expect_true(is.data.frame(ev))
  expect_true(ev$n_valid > 0)
  expect_true(is.finite(ev$qtl_pvalue))
  expect_true("fp_any_bonf" %in% names(ev))
  expect_true("geno_curve_rmse" %in% names(ev))
  expect_true("geno_curve_r2" %in% names(ev))
  expect_true("geno_sample_curve_rmse" %in% names(ev))
  expect_true("geno_sample_curve_r2" %in% names(ev))
})
