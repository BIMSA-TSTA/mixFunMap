test_that("a custom linear mean agrees with Gaussian ML on the time means", {
  index <- c(0, 0.5, 1, 2, 3, 4.5, 6, 7)
  y <- 2 + 0.6 * index + 0.07 * cos(3 * index)
  pheno <- cbind(y - 0.1, y, y + 0.1)
  pheno[3, 1] <- NA_real_
  line <- mean_custom(
    mu = function(theta, index) theta[1] + theta[2] * index,
    jac = function(theta, index) cbind(B0 = 1, B1 = index),
    init = c(0, 0), par_names = c("B0", "B1")
  )
  result <- compare_mean_models(pheno, index, list(line = line, flat = mean_lop(0)))
  ref <- stats::lm(rowMeans(pheno, na.rm = TRUE) ~ index)
  best <- result$table[result$table$selected, ]

  expect_identical(result$criterion, "BIC")
  expect_identical(result$best_mean$family, "custom")
  expect_equal(best$npar, 2)
  expect_equal(best$logLik, as.numeric(stats::logLik(ref)), tolerance = 1e-6)
  expect_equal(best$AIC, stats::AIC(ref), tolerance = 1e-6)
  expect_equal(best$BIC, stats::BIC(ref), tolerance = 1e-6)
  expect_equal(as.numeric(result$coefficients[[best$model]]),
               as.numeric(stats::coef(ref)), tolerance = 1e-5)
  expect_equal(as.numeric(result$fitted[, best$model]),
               as.numeric(stats::fitted(ref)), tolerance = 1e-5)
})

test_that("AIC and BIC can choose different orders from the same Legendre grid", {
  index <- seq(-1, 1, length.out = 24)
  u <- qr.Q(qr(lop_basis(index, 3)))
  y <- 2 + index + sqrt(expm1(2.6 / length(index))) * u[, 3] + u[, 4]
  pheno <- cbind(y - 0.1, y + 0.1)
  grid <- mean_lop("auto", degree_candidates = 1:2)
  a <- compare_mean_models(pheno, index, list(grid), criterion = "AIC")
  b <- compare_mean_models(pheno, index, list(grid), criterion = "BIC")

  expect_setequal(a$table$degree, 1:2)
  expect_equal(a$best_mean$degree, 2)
  expect_equal(b$best_mean$degree, 1)
  expect_equal(a$table$delta, a$table$AIC - min(a$table$AIC))
  expect_equal(b$table$delta, b$table$BIC - min(b$table$BIC))
  expect_equal(resolve_mean_fun(grid, pheno, index)$degree, b$best_mean$degree)
  automatic <- resolve_mean_fun(mean_auto(list(grid), criterion = "AIC"), pheno, index)
  expect_equal(automatic$degree, a$best_mean$degree)
  expect_identical(automatic$selected_by, "AIC")
  expect_equal(automatic$model_selection, a$table)
})

test_that("the sigmoid group compares only logistic and Gompertz", {
  index <- seq(0, 12, length.out = 31)
  for (model in list(mean_logistic(), mean_gompertz())) {
    y <- model$mu(c(3, 1.1, 6), index) + 0.005 * sin(5 * index)
    result <- compare_mean_models(cbind(y - 0.1, y + 0.1), index, "sigmoid")
    expect_identical(result$table$model, c("logistic", "gompertz"))
    expect_identical(result$best_mean$builtin_id, model$builtin_id)
    expect_equal(sum(result$table$selected), 1)
    expect_true(all(result$table$converged[is.na(result$table$degree)]))
    expect_equal(result$table$delta[result$table$selected], 0)
  }
})

test_that("failed or saturated candidates cannot win or hide usable candidates", {
  index <- 0:5
  pheno <- cbind(index, index + cos(index))
  rownames(pheno) <- paste0("day", index)
  bad <- mean_custom(
    mu = function(theta, index) stop("invalid trajectory"),
    jac = function(theta, index) matrix(1, length(index), 1),
    init = 1, par_names = "B0"
  )
  invalid <- list(bad, mean_lop(5))
  result <- compare_mean_models(pheno, index, c(invalid, list(mean_lop(1))))
  tab <- result$table
  expect_equal(nrow(tab), 3)
  expect_equal(tab$degree[tab$selected], 1)
  expect_true(all(!tab$converged[!tab$selected]))
  expect_true(all(nzchar(tab$reason[!tab$selected], keepNA = TRUE)))
  expect_no_warning(plot <- plot_mean_comparison(result))
  expect_s3_class(plot, "ggplot")
  expect_error(compare_mean_models(pheno, index, invalid))
  expect_error(compare_mean_models(pheno, rev(index), "sigmoid"), "strictly increasing")
  pheno[1, ] <- NA_real_
  expect_error(compare_mean_models(pheno, index, "sigmoid"), "observed phenotype")
})

test_that("selection requires an explicit, unambiguous candidate set", {
  index <- 0:12
  y <- cbind(index + sin(index), index)
  expect_error(compare_mean_models(y, index), "Specify candidates")
  expect_error(mean_auto(), "Specify candidates")
  expect_error(mean_auto("log"), "Unknown candidate")
  expect_error(mean_auto("sigmoid", degree_candidates = 2:4), "requires")
  expect_error(mean_auto("lop", degree_candidates = 1.5), "non-negative integers")
  expect_error(mean_auto(list()), "non-empty")
  explicit <- compare_mean_models(y, index, c("Logistic", "Gompertz"))
  group <- resolve_mean_fun(mean_auto("sigmoid"), y, index)
  expect_equal(group$model_selection, explicit$table)
})

test_that("specified LOP degrees and mixed candidate lists survive deferred selection", {
  index <- 0:15
  y <- cbind(1 + 0.1 * index^2 + sin(index))
  grid <- c(2L, 4L, 6L)
  lop <- compare_mean_models(y, index, "LOP", degree_candidates = grid)
  expect_identical(lop$table$degree, grid)
  expect_equal(lop$table, compare_mean_models(y, index, mean_lop(degree_candidates = grid))$table)
  custom <- mean_custom(
    function(theta, index) rep(theta[1], length(index)),
    function(theta, index) matrix(1, length(index), 1),
    init = 1, par_names = "b"
  )
  candidates <- list("sigmoid", "legendre", flat = custom)
  result <- compare_mean_models(y, index, candidates, "AIC", degree_candidates = grid)
  spec <- mean_auto(candidates, criterion = "AIC", degree_candidates = grid)
  expect_identical(result$table$model,
                   c("logistic", "gompertz", "lop_2", "lop_4", "lop_6", "flat"))
  expect_equal(resolve_mean_fun(spec, y, index)$model_selection, result$table)
})

test_that("the single-environment fitter retains the pre-scan decision", {
  index <- 0:9
  y <- 1 + index / 4 + 0.01 * cos(2 * index)
  pheno <- outer(y, seq(-0.1, 0.1, length.out = 12), "+")
  ids <- paste0("s", seq_len(ncol(pheno)))
  colnames(pheno) <- ids
  K <- diag(ncol(pheno))
  dimnames(K) <- list(ids, ids)
  candidates <- list(mean_lop(1), mean_lop(3))
  selection <- compare_mean_models(pheno, index, candidates)
  fit <- fit_mixfunmap(pheno, index, K = K, mean = mean_auto(candidates),
                       var_method = "fixed", max_outer = 3, verbose = FALSE)
  expect_s3_class(fit, "mixfunmap_fit")
  expect_equal(fit$mean$degree, selection$best_mean$degree)
  expect_equal(fit$mean$model_selection, selection$table)
  geno <- rbind(m1 = rep(0:1, 6L), m2 = rep(0:1, each = 6L))
  colnames(geno) <- ids
  scan <- scan_mixfunmap(fit, geno = geno, cores = 1, max_outer_snp = 2)
  expect_s3_class(scan, "mixfunmap_scan")
  expect_equal(nrow(scan$beta), nrow(geno))
  expect_true(all(is.finite(scan$beta[, "pval"])))
})

test_that("a custom curve can win against all built-in families", {
  index <- seq(0, 2 * pi, length.out = 35)
  y <- 2 + 0.5 * cos(2 * index) + 0.01 * sin(9 * index)
  periodic <- mean_custom(
    mu = function(theta, index) theta[1] + theta[2] * cos(2 * index),
    jac = function(theta, index) cbind(1, cos(2 * index)),
    init = function(pheno, index) c(mean(pheno), 0),
    clip = function(theta_mat, index) {
      theta_mat[, 2] <- pmax(0, theta_mat[, 2])
      theta_mat
    },
    par_names = c("offset", "size"), name = "logistic"
  )
  models <- list("logistic", "gompertz", "legendre", periodic)
  z <- compare_mean_models(cbind(y, y), index, models, criterion = "AIC")
  expect_identical(z$best_mean$family, "custom")
  expect_identical(anyDuplicated(z$table$model), 0L)
  expect_equal(unname(z$coefficients[[which(z$table$selected)]]), c(2, 0.5),
               tolerance = 1e-5)
  expect_equal(length(ggplot2::ggplot_build(plot_mean_comparison(z))$data), 2L)
})

test_that("an extrapolated inflection time and a singular Jacobian are visible", {
  index <- seq(0, 10, length.out = 20)
  y <- logistic_mu(c(3, 0.25, 12), index)
  redundant <- mean_custom(
    function(theta, index) rep(sum(theta), length(index)),
    function(theta, index) matrix(1, length(index), 2),
    init = c(0, 0), par_names = c("a", "b")
  )
  z <- compare_mean_models(cbind(y, y), index, list(mean_logistic(), redundant))
  expect_true(z$table$t0_outside[1])
  expect_false(z$table$at_boundary[1])
  expect_match(z$table$reason[2], "Rank-deficient")
  expect_true(is.na(z$table$BIC[2]))
})
