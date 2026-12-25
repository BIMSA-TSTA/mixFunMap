joint_gxe_requested_statistics <- function(gxe_statistics = "wald",
                                           primary_gxe = "wald") {
  gxe_statistics <- as.character(gxe_statistics)
  primary_gxe <- as.character(primary_gxe)[1]
  if (!identical(gxe_statistics, "wald") || !identical(primary_gxe, "wald")) {
    stop("The manuscript joint GxE scan supports only the Wald statistic.", call. = FALSE)
  }
  list(statistics = "wald", primary = "wald")
}

make_joint_gxe_contrast <- function(Xfix, mean_fun, fixed_effect_mask = NULL,
                                    tolerance = 1e-10) {
  mean_fun <- validate_mean_fun(mean_fun)
  expected <- c("E1_A", "E1_K", "E1_T0", "E2_A", "E2_K", "E2_T0")
  if (!identical(mean_fun$par_names, expected)) {
    stop("The joint parameter GxE test requires the six-parameter joint logistic mean.",
         call. = FALSE)
  }
  fixed_effect_mask <- validate_fixed_effect_mask(
    fixed_effect_mask, Xfix, mean_fun
  )
  coefficient_map <- fixed_effect_coefficient_map(
    Xfix, mean_fun, fixed_effect_mask
  )
  snp_rows <- coefficient_map$active & coefficient_map$covariate == "SNP"
  if (sum(snp_rows) != 6L ||
      !setequal(coefficient_map$parameter[snp_rows], expected)) {
    stop("All six environment-specific SNP coefficients must be estimable.",
         call. = FALSE)
  }

  A <- matrix(0, 3L, sum(fixed_effect_mask))
  C_snp <- cbind(-diag(3L), diag(3L))
  rownames(A) <- rownames(C_snp) <- paste0("delta_", c("A", "K", "T0"))
  colnames(C_snp) <- expected
  for (k in seq_len(3L)) {
    env1 <- coefficient_map$active_index[
      coefficient_map$active & coefficient_map$covariate == "SNP" &
        coefficient_map$parameter == expected[k]
    ]
    env2 <- coefficient_map$active_index[
      coefficient_map$active & coefficient_map$covariate == "SNP" &
        coefficient_map$parameter == expected[k + 3L]
    ]
    if (length(env1) != 1L || length(env2) != 1L ||
        anyNA(c(env1, env2))) {
      stop("Could not map the joint SNP coefficients into the GxE contrast.",
           call. = FALSE)
    }
    A[k, env1] <- -1
    A[k, env2] <- 1
  }
  contrast_rank <- qr(A, tol = tolerance)$rank
  list(
    A = A,
    d = numeric(3L),
    C_snp = C_snp,
    rank = as.integer(contrast_rank),
    coefficient_map = coefficient_map,
    fixed_effect_mask = fixed_effect_mask
  )
}

joint_gxe_beta <- function(b_hat, Xfix, mean_fun, fixed_effect_mask = NULL) {
  mean_fun <- validate_mean_fun(mean_fun)
  fixed_effect_mask <- validate_fixed_effect_mask(
    fixed_effect_mask, Xfix, mean_fun
  )
  b_full <- expand_fixed_effect_coefficients(
    b_hat, fixed_effect_mask, Xfix, mean_fun
  )
  B <- vec_to_B(b_full, ncol(Xfix), mean_fun$npar)
  snp_row <- match("SNP", colnames(Xfix))
  if (is.na(snp_row)) stop("Xfix must contain an SNP column.", call. = FALSE)
  beta <- as.numeric(B[snp_row, ])
  names(beta) <- mean_fun$par_names
  beta
}

compute_joint_gxe_wald <- function(b_hat, Vbeta, contrast,
                                   eigen_tolerance = 1e-10) {
  empty <- list(
    ok = FALSE, statistic = NA_real_, pval = NA_real_,
    rank = NA_integer_, condition = NA_real_, covariance = NULL,
    delta = rep(NA_real_, 3L), reason = NULL
  )
  A <- contrast$A
  b_hat <- as.numeric(b_hat)
  Vbeta <- as.matrix(Vbeta)
  if (length(b_hat) != ncol(A) ||
      !identical(dim(Vbeta), c(ncol(A), ncol(A))) ||
      any(!is.finite(b_hat)) || any(!is.finite(Vbeta))) {
    empty$reason <- "the unrestricted fixed-effect covariance is unavailable or non-finite"
    return(empty)
  }
  symmetry_scale <- max(1, max(abs(Vbeta)))
  if (max(abs(Vbeta - t(Vbeta))) > eigen_tolerance * symmetry_scale) {
    empty$reason <- "the unrestricted fixed-effect covariance is not symmetric"
    return(empty)
  }
  Vbeta <- (Vbeta + t(Vbeta)) / 2
  delta <- as.numeric(A %*% b_hat - contrast$d)
  covariance <- A %*% Vbeta %*% t(A)
  covariance <- (covariance + t(covariance)) / 2
  eig <- tryCatch(
    eigen(covariance, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NULL
  )
  empty$delta <- delta
  empty$covariance <- covariance
  if (is.null(eig) || length(eig) != 3L || any(!is.finite(eig))) {
    empty$reason <- "the GxE contrast covariance eigendecomposition failed"
    return(empty)
  }
  eig_scale <- max(abs(eig))
  rank <- if (!is.finite(eig_scale) || eig_scale <= 0) 0L else
    sum(eig > eigen_tolerance * eig_scale)
  condition <- if (rank == 3L) max(eig) / min(eig) else Inf
  empty$rank <- as.integer(rank)
  empty$condition <- condition
  if (rank != 3L || min(eig) <= 0) {
    empty$reason <- "the GxE contrast covariance is not positive definite with rank 3"
    return(empty)
  }
  statistic <- compute_wald_quadratic(delta, covariance,
                                      tolerance = eigen_tolerance)
  if (!is.finite(statistic)) {
    empty$reason <- "the 3-df Wald quadratic form could not be computed"
    return(empty)
  }
  pval <- max(
    stats::pchisq(statistic, df = 3L, lower.tail = FALSE),
    .Machine$double.xmin
  )
  empty$ok <- TRUE
  empty$statistic <- statistic
  empty$pval <- pval
  empty$reason <- ""
  empty
}

refresh_joint_p3d_fit <- function(fit_obj, fit, Xfix, cache = NULL) {
  mask <- validate_fixed_effect_mask(
    fit_obj$fixed_effect_mask %||% NULL, Xfix, fit$mean
  )
  sol <- direct_joint_refresh(fit_obj, fit, Xfix, mask, cache)
  if (is.null(sol)) {
    lin <- build_linearized_mats(
      fit$pheno_joint, fit$t_joint, fit_obj$theta, Xfix,
      mean_fun = fit$mean, fixed_effect_mask = mask
    )
    sol <- solve_lmm(
      lin$ytil, lin$Xstar, lin$Zstar, fit$K,
      fit$phi, fit$gamma, fit$tau2, nrow(fit$pheno_joint),
      solver = "henderson", fallback = FALSE, resid_cov = fit$resid_cov,
      resid_rho = fit$resid_par %||% fit$resid_rho,
      random_cov = fit$random_cov %||% NULL,
      random_rho = fit$random_rho %||% NULL,
      cache = cache, fixed_variance = TRUE
    )
  }
  if (!isTRUE(sol$ok) || !is.finite(sol$ml_nll %||% NA_real_)) {
    fit_obj$refresh_ok <- FALSE
    fit_obj$refresh_reason <- sol$error_message %||% "final Henderson refresh failed"
    return(fit_obj)
  }
  fit_obj$b_hat <- as.numeric(sol$b_hat)
  fit_obj$u_hat <- as.numeric(sol$u_hat)
  fit_obj$Vbeta <- sol$Vbeta %||% NULL
  fit_obj$XtVinvX <- sol$XtVinvX %||% NULL
  fit_obj$ml_nll <- as.numeric(sol$ml_nll)
  fit_obj$fixed_effect_mask <- mask
  fit_obj$coefficient_map <- fixed_effect_coefficient_map(Xfix, fit$mean, mask)
  fit_obj$refresh_ok <- TRUE
  fit_obj$refresh_reason <- ""
  fit_obj
}

joint_gxe_parameter_boundary <- function(b_hat, Xfix, mean_fun, index,
                                         tolerance = 1e-6) {
  beta <- joint_gxe_beta(b_hat, Xfix, mean_fun)
  b_full <- expand_fixed_effect_coefficients(
    b_hat, validate_fixed_effect_mask(NULL, Xfix, mean_fun), Xfix, mean_fun
  )
  B <- vec_to_B(b_full, ncol(Xfix), 6L)
  snp_row <- match("SNP", colnames(Xfix))
  X0 <- Xfix
  X0[, snp_row] <- 0
  theta0 <- X0 %*% B
  tmin <- min(index)
  tmax <- max(index)
  trng <- diff(range(index))
  if (!is.finite(trng) || trng <= 0) trng <- 1
  t0_lower <- tmin - 2 * trng
  t0_upper <- tmax + 2 * trng
  any(vapply(0:1, function(g) {
    theta <- sweep(theta0, 2, g * beta, `+`)
    positive <- theta[, c(1, 2, 4, 5), drop = FALSE]
    t0 <- theta[, c(3, 6), drop = FALSE]
    any(!is.finite(theta)) ||
      any(positive <= 1e-4 * (1 + tolerance)) ||
      any(t0 <= t0_lower + tolerance * max(1, abs(t0_lower))) ||
      any(t0 >= t0_upper - tolerance * max(1, abs(t0_upper)))
  }, logical(1)))
}

joint_gxe_curve_reconstruction <- function(b_hat, Xfix, mean_fun, index) {
  curves <- joint_curve_reconstruction(b_hat, Xfix, mean_fun, index)
  effect_env1 <- curves$env1_g1 - curves$env1_g0
  effect_env2 <- curves$env2_g1 - curves$env2_g0
  c(curves[c("env1_g0", "env1_g1", "env2_g0", "env2_g1", "D0", "D1")], list(
    snp_effect_env1 = effect_env1,
    snp_effect_env2 = effect_env2,
    gxe_effect_descriptive = effect_env2 - effect_env1
  ))
}

joint_gxe_lambda <- function(statistic, valid) {
  statistic <- as.numeric(statistic)
  valid <- as.logical(valid) & is.finite(statistic) & statistic >= 0
  if (!any(valid)) return(NA_real_)
  stats::median(statistic[valid]) / stats::qchisq(0.5, df = 3L)
}

joint_gxe_separate_fit_start <- function(fit, Xfix, max_outer = 30L,
                                         tol_parameter = 1e-4,
                                         tol_ml = 1e-7,
                                         tol_curve = tol_parameter,
                                         optimization = "auto") {
  fits <- vector("list", 2L)
  for (environment in seq_len(2L)) {
    base <- fit$separate_fits[[environment]]
    pheno <- if (environment == 1L) fit$pheno_env1 else fit$pheno_env2
    if (is.null(base) || !isTRUE(base$usable)) return(NULL)
    fits[[environment]] <- tryCatch(
      fit_curve_param_LMM(
        pheno = pheno,
        t = fit$index,
        Xfix = Xfix,
        K = fit$K,
        max_outer = max_outer,
        tol_theta = tol_parameter,
        tol_ml = tol_ml,
        relative_theta = TRUE,
        convergence_metric = "profile_fixed_effects",
        theta_quantile = 0.99,
        theta_max_multiplier = 10,
        tol_curve = tol_curve,
        theta_init = base$theta, optimization = optimization,
        var_init = marker_var_init(base),
        fix_var = TRUE,
        verbose = FALSE,
        damp_alpha = base$damp_alpha %||% fit$damp_alpha %||% 0.2,
        solver = "henderson",
        reml_engine = "henderson",
        mean_fun = fit$base_mean %||% mean_logistic(),
        resid_cov = base$resid_cov %||% NULL,
        tau2_lower = base$tau2_lower %||% rep(1e-6, 3L),
        tau2_upper = base$tau2_upper %||% rep(50, 3L)
      ),
      error = function(e) NULL
    )
    if (is.null(fits[[environment]]) || !isTRUE(fits[[environment]]$usable) ||
        any(!is.finite(fits[[environment]]$theta))) return(NULL)
  }
  cbind(fits[[1L]]$theta, fits[[2L]]$theta)
}

joint_serial_first_steps <- function(indices, geno, fit, run_one) {
  ctx <- fast_first_step_context(fit, fit$K, fit$include_intercept,
                                 n_markers = length(indices))
  if (is.null(ctx)) return(lapply(indices, run_one))
  results <- vector("list", length(indices))
  for (start in seq.int(1L, length(indices), by = 64L)) {
    ii <- start:min(start + 63L, length(indices))
    rows <- indices[ii]
    steps <- fast_first_steps(
      fit, geno[rows, , drop = FALSE], fit$K, fit$include_intercept, ctx
    )
    results[ii] <- lapply(seq_along(rows), function(j) {
      run_one(rows[j], if (is.null(steps)) NULL else steps[[j]])
    })
  }
  results
}

scan_joint_gxe <- function(fit,
                           geno,
                           gxe_statistics = "wald",
                           primary_gxe = "wald",
                           genotype_levels = c(0, 1),
                           genetic_model = c("binary", "additive"),
                           cores = 1L,
                           cluster = NULL,
                           max_outer_snp = 30L,
                           tol_parameter = 1e-5,
                           tol_ml = 1e-7,
                           tol_curve = tol_parameter,
                           eigen_tolerance = 1e-10,
                           retry_failed_alt = TRUE,
                           return_curves = FALSE,
                           verbose = FALSE,
                           optimization = fit$optimization %||% "auto") {
  optimization <- match.arg(optimization, c("auto", "legacy"))
  if (!inherits(fit, "mixfunmap_joint_fit")) {
    stop("parameter_gxe requires fit_mixfunmap_joint().", call. = FALSE)
  }
  requested <- joint_gxe_requested_statistics(gxe_statistics, primary_gxe)
  genotype_spec <- validate_joint_genotype_spec(genetic_model, genotype_levels)
  genetic_model <- genotype_spec$genetic_model
  genotype_levels <- genotype_spec$genotype_levels
  if (!isTRUE(fit$usable) || !isTRUE(fit$converged)) {
    stop("The joint SNP-free model must be usable and converged before scanning.",
         call. = FALSE)
  }
  cores <- as.integer(cores)[1]
  if (!is.finite(cores) || cores < 1L) stop("cores must be at least 1.", call. = FALSE)
  if (!is.null(cluster) && !inherits(cluster, "cluster")) {
    stop("cluster must be NULL or a parallel cluster object.", call. = FALSE)
  }
  geno <- as.matrix(geno)
  if (ncol(geno) != ncol(fit$pheno_env1)) {
    stop("geno must have one column per fitted sample.", call. = FALSE)
  }
  marker_names <- rownames(geno) %||% paste0("SNP", seq_len(nrow(geno)))
  variance_boundary <- joint_variance_boundary(fit)
  var_init <- joint_p3d_var_init(fit)
  cache <- new_scan_cache(optimization, "henderson", fit$K)
  contrast_template <- if (optimization == "auto") tryCatch({
    X0 <- make_Xfix(rep(0, ncol(geno)), fit$Q, ncol(geno), fit$include_intercept)
    make_joint_gxe_contrast(X0, fit$mean)
  }, error = function(e) NULL) else NULL
  beta_names <- paste0("beta", fit$mean$par_names)
  numeric_names <- c(
    beta_names, "delta_A", "delta_K", "delta_T0",
    "wald3df", "wald_pval", "wald_log10p", "wald_cov_rank",
    "wald_cov_condition", "wald_valid", "alt_ml_nll", "alt_converged",
    "variance_boundary", "curve_boundary",
    "pval", "log10p", "valid", "bonferroni_p", "bh_q",
    "wald_bonferroni_p", "wald_bh_q"
  )

  scan_one <- function(i, first_step = NULL, dosage = NULL) {
    helper_names <- c(
      "%||%", "joint_genotype_failure", "make_Xfix",
      "is_snp_fixed_effect_estimable", "make_joint_gxe_contrast",
      "fit_curve_param_LMM", "refresh_joint_p3d_fit",
      "joint_gxe_parameter_boundary", "joint_gxe_separate_fit_start",
      "joint_gxe_beta", "compute_joint_gxe_wald",
      "joint_gxe_curve_reconstruction"
    )
    base::list2env(
      base::mget(
        helper_names,
        envir = base::asNamespace("mixFunMap"),
        inherits = FALSE
      ),
      envir = base::environment()
    )
    snp <- as.numeric(if (is.null(dosage)) geno[i, ] else dosage)
    empty <- stats::setNames(rep(NA_real_, length(numeric_names)), numeric_names)
    empty[c("wald_valid", "alt_converged", "variance_boundary",
            "curve_boundary", "valid")] <- 0
    empty["variance_boundary"] <- as.numeric(variance_boundary)
    result <- list(
      values = empty, status = "failed", reason = "",
      wald_status = "failed",
      wald_reason = "",
      curves = NULL
    )
    fail_scan <- function(status, reason) {
      result$status <- status
      result$reason <- reason
      result$wald_reason <- reason
      result
    }
    if (isTRUE(variance_boundary)) {
      return(fail_scan(
        "variance_boundary",
        "the shared P3D variance fit is on an optimization boundary"
      ))
    }
    genotype_failure <- joint_genotype_failure(
      snp, genetic_model = genetic_model, genotype_levels = genotype_levels
    )
    if (!is.null(genotype_failure)) {
      return(fail_scan("invalid_genotype", genotype_failure))
    }
    if (length(unique(snp)) < 2L) {
      return(fail_scan("not_estimable", "marker is monomorphic"))
    }
    Xfix <- make_Xfix(snp, fit$Q, ncol(fit$pheno_env1), fit$include_intercept)
    if (!is_snp_fixed_effect_estimable(Xfix)) {
      return(fail_scan(
        "not_estimable", "SNP is collinear with nuisance covariates"
      ))
    }
    contrast <- contrast_template %||% tryCatch(
      make_joint_gxe_contrast(Xfix, fit$mean),
      error = function(e) e
    )
    if (inherits(contrast, "error") || contrast$rank != 3L) {
      reason <- if (inherits(contrast, "error")) conditionMessage(contrast) else
        "the parameter GxE contrast rank is not 3"
      return(fail_scan("contrast_failed", reason))
    }

    fit_alt_once <- function(theta_start, initial, mode) tryCatch(
      fit_curve_param_LMM(
        pheno = fit$pheno_joint,
        t = fit$t_joint,
        Xfix = Xfix,
        K = fit$K,
        max_outer = max_outer_snp,
        tol_theta = tol_parameter,
        tol_ml = tol_ml,
        relative_theta = TRUE,
        convergence_metric = "profile_fixed_effects",
        theta_quantile = 0.99,
        theta_max_multiplier = 10,
        tol_curve = tol_curve,
        theta_init = theta_start, optimization = mode, cache = cache,
        first_step = initial, scan_only = TRUE,
        var_init = var_init,
        fix_var = TRUE,
        verbose = FALSE,
        damp_alpha = fit$damp_alpha %||% 0.2,
        solver = "henderson",
        reml_engine = "henderson",
        mean_fun = fit$mean,
        resid_cov = fit$resid_cov,
        random_cov = fit$random_cov,
        tau2_lower = fit$tau2_lower %||% rep(1e-6, 6L),
        tau2_upper = fit$tau2_upper %||% rep(50, 6L)
      ),
      error = function(e) list(
        usable = FALSE, converged = FALSE, fail_reason = conditionMessage(e)
      )
    )
    fit_alt <- function(theta_start, initial = NULL) {
      res <- fit_alt_once(theta_start, initial, optimization)
      if (is.null(initial) && identical(res$fail_reason, "ambiguous joint stopping criterion"))
        res <- fit_alt_once(theta_start, NULL, "legacy")
      res
    }
    alt <- fit_alt(fit$theta, first_step)
    alt_start_used <- "joint_null"
    alt_ready <- function(candidate) {
      isTRUE(candidate$usable) && isTRUE(candidate$converged) &&
        all(is.finite(candidate$b_hat %||% NA_real_))
    }
    if (isTRUE(alt_ready(alt))) alt <- refresh_joint_p3d_fit(alt, fit, Xfix, cache$refresh)
    needs_retry <- !isTRUE(alt_ready(alt)) || !isTRUE(alt$refresh_ok) ||
      any(!is.finite(alt$b_hat %||% NA_real_)) ||
      !is.finite(alt$ml_nll %||% NA_real_) ||
      joint_gxe_parameter_boundary(
        alt$b_hat %||% numeric(), Xfix, fit$mean, fit$index,
        tolerance = if (is.null(first_step)) 1e-6 else 1e-5
      )
    if (!is.null(first_step) && isTRUE(needs_retry)) return(NULL)
    if (isTRUE(retry_failed_alt) && isTRUE(needs_retry)) {
      theta_separate <- joint_gxe_separate_fit_start(
        fit, Xfix, optimization = optimization,
        max_outer = max(10L, min(as.integer(max_outer_snp), 30L)),
        tol_parameter = max(tol_parameter, 1e-4),
        tol_ml = tol_ml,
        tol_curve = max(tol_curve, 1e-4)
      )
      if (!is.null(theta_separate)) {
        alt_separate <- fit_alt(theta_separate)
        if (isTRUE(alt_ready(alt_separate))) {
          alt_separate <- refresh_joint_p3d_fit(alt_separate, fit, Xfix, cache$refresh)
        }
        separate_ready <- isTRUE(alt_ready(alt_separate)) &&
          isTRUE(alt_separate$refresh_ok) &&
          all(is.finite(alt_separate$b_hat)) &&
          is.finite(alt_separate$ml_nll) &&
          !joint_gxe_parameter_boundary(
            alt_separate$b_hat, Xfix, fit$mean, fit$index
          )
        if (isTRUE(separate_ready)) {
          alt <- alt_separate
          alt_start_used <- "separate_environment_retry"
        }
      }
    }
    result$values["alt_converged"] <- as.numeric(isTRUE(alt$converged))
    if (!isTRUE(alt$usable) || !isTRUE(alt$converged) ||
        any(!is.finite(alt$b_hat %||% NA_real_))) {
      reason <- alt$fail_reason %||% if (!isTRUE(alt$converged))
        "unrestricted model did not meet convergence criteria" else
          "unrestricted model failed"
      return(fail_scan("alt_failed", reason))
    }
    if (!isTRUE(alt$refresh_ok) || any(!is.finite(alt$b_hat)) ||
        !is.finite(alt$ml_nll)) {
      return(fail_scan(
        "alt_refresh_failed", alt$refresh_reason %||% "unrestricted final refresh failed"
      ))
    }
    beta <- joint_gxe_beta(
      alt$b_hat, Xfix, fit$mean, alt$fixed_effect_mask
    )
    result$values[beta_names] <- beta
    result$values[c("delta_A", "delta_K", "delta_T0")] <- beta[4:6] - beta[1:3]
    result$values["alt_ml_nll"] <- alt$ml_nll
    curve_boundary <- joint_gxe_parameter_boundary(
      alt$b_hat, Xfix, fit$mean, fit$index
    )
    result$values["curve_boundary"] <- as.numeric(curve_boundary)
    if (isTRUE(curve_boundary)) {
      return(fail_scan(
        "curve_boundary", "an environment-by-genotype logistic parameter is on a clipping boundary"
      ))
    }

    if ("wald" %in% requested$statistics) {
      wald <- compute_joint_gxe_wald(
        alt$b_hat, alt$Vbeta, contrast, eigen_tolerance
      )
      if (!is.null(first_step) &&
          (!isTRUE(wald$ok) || !is.finite(wald$condition) ||
           wald$condition * eigen_tolerance >= 0.5)) return(NULL)
      result$values[c("wald_cov_rank", "wald_cov_condition")] <-
        c(wald$rank, wald$condition)
      if (isTRUE(wald$ok)) {
        result$values[c("wald3df", "wald_pval", "wald_log10p", "wald_valid")] <-
          c(wald$statistic, wald$pval, -log10(wald$pval), 1)
        result$wald_status <- "ok"
        result$wald_reason <- ""
      } else {
        result$wald_reason <- wald$reason %||% "Wald test failed"
      }
    }

    primary_valid <- result$values["wald_valid"] == 1
    if (isTRUE(primary_valid)) {
      result$values[c("pval", "log10p", "valid")] <- c(
        result$values["wald_pval"], result$values["wald_log10p"], 1
      )
      result$status <- "ok"
      result$reason <- ""
      result$alt_start <- alt_start_used
      if (isTRUE(return_curves)) {
        result$curves <- joint_gxe_curve_reconstruction(
          alt$b_hat, Xfix, fit$mean, fit$index
        )
      }
    } else {
      result$status <- "wald_failed"
      result$reason <- result$wald_reason
      result$alt_start <- alt_start_used
    }
    result
  }

  marker_count <- nrow(geno)
  run_one <- function(i, first_step = NULL, dosage = NULL) {
    if (isTRUE(verbose)) {
      message("Scanning ", marker_names[i], " (", i, "/", marker_count, ")")
    }
    if (!is.null(first_step)) {
      candidate <- tryCatch(scan_one(i, first_step, dosage), error = function(e) NULL)
      if (!is.null(candidate)) return(candidate)
    }
    tryCatch(scan_one(i, dosage = dosage), error = function(e) {
      empty <- stats::setNames(rep(NA_real_, length(numeric_names)), numeric_names)
      empty[c("wald_valid", "alt_converged", "variance_boundary",
              "curve_boundary", "valid")] <- 0
      list(
        values = empty, status = "error", reason = conditionMessage(e),
        wald_status = "failed",
        wald_reason = conditionMessage(e),
        alt_start = NA_character_, curves = NULL
      )
    })
  }

  scan_environment <- new.env(parent = baseenv())
  worker_bindings <- c(
    "geno", "genotype_levels", "genetic_model", "variance_boundary", "fit", "var_init",
    "max_outer_snp", "tol_parameter", "tol_ml", "tol_curve", "eigen_tolerance",
    "verbose", "retry_failed_alt", "return_curves", "marker_names", "numeric_names",
    "beta_names", "requested", "optimization", "cache", "contrast_template", "marker_count"
  )
  for (name in worker_bindings) {
    assign(name, get(name, envir = environment()), envir = scan_environment)
  }
  environment(scan_one) <- scan_environment
  assign("scan_one", scan_one, envir = scan_environment)
  environment(run_one) <- scan_environment

  started <- proc.time()[["elapsed"]]
  groups <- marker_groups(geno, optimization == "auto")
  marker_index <- groups$keep
  share <- optimization == "auto" && !isTRUE(variance_boundary) &&
    length(marker_index) >= 8L && isTRUE(max_outer_snp >= 2L)
  scan_cluster <- cluster
  if (is.null(scan_cluster) && cores > 1L) {
    scan_cluster <- parallel::makePSOCKcluster(min(cores, length(marker_index)))
    on.exit(parallel::stopCluster(scan_cluster), add = TRUE)
  }
  results <- if (!is.null(scan_cluster)) {
    worker_package_path <- tryCatch(
      getNamespaceInfo(asNamespace("mixFunMap"), "path"),
      error = function(e) ""
    )
    worker_use_source <- nzchar(worker_package_path) &&
      file.exists(file.path(worker_package_path, "R", "joint_gxe.R"))
    worker_library_path <- if (worker_use_source) "" else
      dirname(worker_package_path)
    parallel::clusterExport(
      scan_cluster,
      c("worker_package_path", "worker_use_source", "worker_library_path"),
      envir = environment()
    )
    parallel::clusterEvalQ(scan_cluster, {
      Sys.setenv(
        OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
        MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1"
      )
      if (isTRUE(worker_use_source)) {
        pkgload::load_all(worker_package_path, quiet = TRUE, compile = FALSE,
                          export_all = FALSE)
      } else {
        suppressPackageStartupMessages(
          library(mixFunMap, lib.loc = worker_library_path)
        )
        if (!identical(normalizePath(getNamespaceInfo(asNamespace("mixFunMap"), "path")),
                       normalizePath(worker_package_path))) {
          stop("The worker has a different mixFunMap installation loaded. Use fresh workers.")
        }
      }
      NULL
    })
    if (optimization == "auto" && length(marker_index)) {
      pooled_marker_scan(scan_cluster, marker_index, geno, run_one, fit, fit$K,
                         fit$include_intercept, share)
    } else parallel::parLapply(scan_cluster, marker_index, run_one)
  } else if (share) {
    joint_serial_first_steps(marker_index, geno, fit, run_one)
  } else {
    lapply(marker_index, run_one)
  }

  results <- results[groups$restore]
  beta <- do.call(rbind, lapply(results, `[[`, "values"))
  rownames(beta) <- marker_names
  valid_wald <- beta[, "wald_valid"] == 1 & is.finite(beta[, "wald_pval"])
  M_valid_wald <- sum(valid_wald)
  if (M_valid_wald) {
    beta[valid_wald, "wald_bonferroni_p"] <- pmin(
      1, beta[valid_wald, "wald_pval"] * M_valid_wald
    )
    beta[valid_wald, "wald_bh_q"] <- stats::p.adjust(
      beta[valid_wald, "wald_pval"], "BH"
    )
  }
  beta[valid_wald, "bonferroni_p"] <- beta[valid_wald, "wald_bonferroni_p"]
  beta[valid_wald, "bh_q"] <- beta[valid_wald, "wald_bh_q"]
  status <- data.frame(
    marker = marker_names,
    status = vapply(results, `[[`, character(1), "status"),
    fail_reason = vapply(results, `[[`, character(1), "reason"),
    wald_status = vapply(results, `[[`, character(1), "wald_status"),
    wald_fail_reason = vapply(results, `[[`, character(1), "wald_reason"),
    alt_start = vapply(results, function(x) x$alt_start %||% NA_character_, character(1)),
    stringsAsFactors = FALSE,
    row.names = marker_names
  )
  curve_effects <- NULL
  if (isTRUE(return_curves)) {
    component_names <- c(
      "env1_g0", "env1_g1", "env2_g0", "env2_g1", "D0", "D1",
      "snp_effect_env1", "snp_effect_env2", "gxe_effect_descriptive"
    )
    curve_effects <- stats::setNames(lapply(component_names, function(component) {
      mat <- matrix(
        NA_real_, nrow(geno), length(fit$index),
        dimnames = list(marker_names, as.character(fit$index))
      )
      for (i in seq_along(results)) {
        if (!is.null(results[[i]]$curves)) mat[i, ] <- results[[i]]$curves[[component]]
      }
      mat
    }), component_names)
  }
  out <- list(
    fit_null = fit,
    optimization = optimization,
    beta = beta,
    status = status,
    curve_effects = curve_effects,
    p3d_variance = joint_p3d_var_init(fit),
    M_valid = M_valid_wald,
    M_valid_wald = M_valid_wald,
    bonferroni_alpha = if (M_valid_wald) 0.05 / M_valid_wald else NA_real_,
    bonferroni_alpha_wald = if (M_valid_wald) 0.05 / M_valid_wald else NA_real_,
    lambda_wald = joint_gxe_lambda(beta[, "wald3df"], valid_wald),
    test_spec = list(
      mode = "parameter_gxe",
      hypothesis = "beta_E2 - beta_E1 equals zero for A, K, and T0",
      contrast = cbind(-diag(3L), diag(3L)),
      df = 3L,
      statistics = requested$statistics,
      primary = requested$primary,
      reference = "chi-square",
      p3d = TRUE,
      genetic_model = genetic_model,
      genotype_scale = genotype_levels,
      curve_effect_note = paste(
        "The reconstructed dynamic effect difference is descriptive and is not",
        "the constraint tested by the 3-df parameter GxE test."
      ),
      multiple_testing = c(primary = "Bonferroni", exploratory = "BH")
    ),
    timing = c(scan_sec = proc.time()[["elapsed"]] - started)
  )
  class(out) <- c(
    "mixfunmap_joint_gxe_scan", "mixfunmap_joint_scan", "mixfunmap_scan", "list"
  )
  out
}
