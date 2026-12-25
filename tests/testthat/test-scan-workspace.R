test_that("first-step reuse cannot change thin and full selection", {
  expect_true(first_step_thin(921,18,22,3,2))
  expect_true(first_step_thin(921,18,22,3,128))
  expect_false(first_step_thin(921,18,22,3,256))
  expect_true(first_step_thin(3200,18,22,3,10000))
})

test_that("the fast logistic refresh preserves the reference products", {
  old <- options(matprod = "default")
  on.exit(options(old))
  n <- 12L
  X <- cbind(1, cos(seq_len(n)), seq_len(n) %% 3)
  theta <- cbind(2 + sin(seq_len(n)), .31, seq_len(n) / 3)
  for (nt in c(6L, 10L, 14L, 22L, 39L)) {
    tt <- seq_len(nt)
    y <- matrix(cos(seq_len(n * nt)), nt)
    mask <- matrix(TRUE, 3L, 3L)
    mask[3L, 2L] <- FALSE
    a <- build_linearized_mats(y, tt, theta, X, fixed_effect_mask = mask)
    b <- reference_linearization(y, tt, theta, X, mean_logistic(), fixed_effect_mask = mask,
                                 optimized = compatible_logistic_product())
    for (k in names(a)) {
      expect_identical(dim(a[[k]]), dim(b[[k]]))
      expect_true(same_inputs(as.numeric(a[[k]]), as.numeric(b[[k]])))
    }
  }
  options(matprod = "internal")
  expect_false(compatible_logistic_product())
})

test_that("cached fixed-variance coefficients retain the direct ML determinant", {
  n <- 18L
  K <- diag(n) + .15
  kin <- henderson_precision_cpp(K)
  X <- cbind(1, cos(seq_len(n)))
  theta <- cbind(2 + sin(seq_len(n)), .31, seq_len(n) / 3)
  lin <- build_linearized_mats(matrix(sin(seq_len(n * 10)), 10), 1:10, theta, X)
  tau <- c(.1, .2, .3)
  S <- make_resid_sigma(.5, .25, 10L)
  a <- solve_lmm_henderson_sigma_cpp(lin$ytil, lin$Xstar, lin$Zstar, K, tau, S)
  b <- solve_fixed_tau_cpp(lin$ytil, lin$Xstar, lin$Zstar, kin$inverse, kin$logdet, tau, S)
  expect_true(a$ok)
  expect_true(same_inputs(a, b))
})
