joint_p3d_var_init <- function(fit) {
  if (is_extended_residual(fit$resid_cov)) {
    out <- list(resid_par = fit$resid_par, tau2 = fit$tau2)
    if (length(fit$random_rho)) out$random_rho <- fit$random_rho
    return(out)
  }
  list(
    phi = as.numeric(fit$phi)[1],
    gamma = rep(as.numeric(fit$gamma), length.out = 2L),
    tau2 = rep(as.numeric(fit$tau2), length.out = 6L),
    resid_rho = as.numeric(fit$resid_rho %||% 0)[1],
    random_rho = fit$random_rho %||% numeric()
  )
}

joint_initial_residual_correlation <- function(
    fit_env1, fit_env2, pheno_env1, pheno_env2, index) {
  fitted_matrix <- function(fit) {
    vapply(seq_len(nrow(fit$theta)), function(i) {
      fit$mean$mu(fit$theta[i, ], index)
    }, numeric(length(index)))
  }
  rho <- suppressWarnings(stats::cor(
    as.numeric(pheno_env1 - fitted_matrix(fit_env1)),
    as.numeric(pheno_env2 - fitted_matrix(fit_env2)),
    use = "pairwise.complete.obs"
  ))
  if (!is.finite(rho)) rho <- 0
  min(max(rho, -0.8), 0.8)
}

fit_mixfunmap_joint <- function(pheno_env1,
                                pheno_env2,
                                index,
                                Q = NULL,
                                K,
                                geno = NULL,
                                mean = mean_logistic(),
                                cov_model = c("correlated", "independent"),
                                kinship_cov = "diagonal",
                                start = "separate_fits",
                                phi_mode = c("estimated", "fixed_one"),
                                engine = c("auto", "henderson"),
                                include_intercept = TRUE,
                                max_outer = 30,
                                max_reml_optim = 100,
                                tol_theta = 1e-4,
                                tol_ml = 1e-7,
                                damp_alpha = 0.2,
                                verbose = TRUE,
                                tol_curve = tol_theta,
                                ..., optimization = c("auto", "legacy"), residual = NULL) {
  optimization <- match.arg(optimization)
  engine <- match.arg(engine)
  phi_mode <- match.arg(phi_mode)
  cov_model <- match.arg(cov_model)
  kinship_cov <- genetic_structure(kinship_cov)
  if (!identical(start, "separate_fits")) {
    stop("The joint model supports only start = 'separate_fits'.", call. = FALSE)
  }
  if (missing(K) || is.null(K)) stop("K is required.", call. = FALSE)

  aligned <- align_mixfunmap_inputs(
    phenotypes = list(pheno_env1 = pheno_env1, pheno_env2 = pheno_env2),
    geno = geno,
    Q = Q,
    K = K,
    index = index
  )
  pheno_env1 <- aligned$phenotypes$pheno_env1
  pheno_env2 <- aligned$phenotypes$pheno_env2
  geno <- aligned$geno
  Q <- aligned$Q
  K <- aligned$K
  index <- as.numeric(aligned$index)

  if (is.character(mean)) {
    if (length(mean) != 1L || !identical(mean, "logistic")) {
      stop("Joint GxE fitting requires mean = mean_logistic().", call. = FALSE)
    }
    mean <- mean_logistic()
  }
  base_mean <- validate_mean_runtime(mean, pheno_env1, index)
  if (!identical(base_mean$builtin_id, "logistic") || base_mean$npar != 3L) {
    stop("Joint GxE fitting requires the built-in mean_logistic().", call. = FALSE)
  }

  tau2_upper_env <- joint_tau_upper(pheno_env1, pheno_env2, index)
  selection <- NULL
  if (inherits(residual, "mixfunmap_residual_auto")) {
    if (kinship_cov == "unstructured")
      stop("Choose a residual structure before fitting a full genetic covariance.", call. = FALSE)
    if (phi_mode == "fixed_one") {
      stop("For automatic selection include 'sad1_fixed_one' in candidates and omit phi_mode.",
           call. = FALSE)
    }
    selection <- screen_joint_residuals(aligned, residual, cov_model, include_intercept)
    residual <- selection$best_residual
  }
  residual <- as_residual_module(residual %||% "sad1")
  if (isTRUE(residual$fixed_one)) phi_mode <- "fixed_one"
  if (phi_mode == "fixed_one" && residual$kind != "sad1") {
    stop("phi_mode = 'fixed_one' applies only to SAD(1).", call. = FALSE)
  }

  solver <- mixfunmap_solver_from_engine(engine)
  dots <- list(...)
  penalty <- dots[["genetic_logdet_penalty"]] %||% 0
  dots[["genetic_logdet_penalty"]] <- NULL
  if (!is.numeric(penalty) || length(penalty) != 1L || !is.finite(penalty) ||
      penalty < 0 || (penalty > 0 && (kinship_cov != "unstructured" ||
                                      residual$kind != "sad1"))) {
    stop("genetic_logdet_penalty must be nonnegative and requires an unstructured joint SAD(1) model when positive.",
         call. = FALSE)
  }
  dots$optimization <- optimization
  dots$theta_init <- NULL
  dots$var_init <- NULL
  dots$fix_var <- NULL
  dots$fix_tau3 <- NULL
  dots$mean_fun <- NULL
  dots$resid_cov <- NULL
  dots$random_cov <- NULL
  dots$relative_theta <- NULL
  dots$convergence_metric <- NULL
  dots$theta_quantile <- NULL
  dots$theta_max_multiplier <- NULL
  dots$tol_curve <- NULL
  dots$tol_ml <- NULL
  dots$tau2_lower <- NULL
  dots$tau2_upper <- NULL

  if (isTRUE(verbose)) {
    message("Fitting the two single-environment Q+K logistic initialization models.")
  }
  separate_args <- c(list(
    t = index,
    Q = Q,
    K = K,
    mean = base_mean,
    include_intercept = include_intercept,
    max_outer = max_outer,
    max_reml_optim = max_reml_optim,
    tol_theta = tol_theta,
    tol_ml = tol_ml,
    relative_theta = TRUE,
    damp_alpha = damp_alpha,
    solver = solver,
    reml_engine = "henderson",
    verbose = verbose,
    fix_tau3 = FALSE,
    tau2_upper = tau2_upper_env
  ), dots)
  fit_env1 <- do.call(qkfunmap_null, c(list(pheno = pheno_env1), separate_args))
  fit_env2 <- do.call(qkfunmap_null, c(list(pheno = pheno_env2), separate_args))
  if (!isTRUE(fit_env1$usable) || !isTRUE(fit_env2$usable)) {
    stop("At least one single-environment initialization fit failed.", call. = FALSE)
  }

  theta_init <- cbind(fit_env1$theta, fit_env2$theta)
  resid_rho <- if (identical(cov_model, "correlated")) {
    joint_initial_residual_correlation(
      fit_env1, fit_env2, pheno_env1, pheno_env2, index
    )
  } else {
    0
  }
  phi_pair <- pmin(pmax(c(fit_env1$phi[1], fit_env2$phi[1]), 1e-4), 0.98)
  phi_init <- stats::plogis(mean(stats::qlogis(phi_pair)))
  var_init <- list(
    phi = if (identical(phi_mode, "fixed_one")) 1 else phi_init,
    gamma = c(fit_env1$gamma[1], fit_env2$gamma[1]),
    tau2 = c(fit_env1$tau2[1:3], fit_env2$tau2[1:3]),
    resid_rho = resid_rho,
    random_rho = numeric()
  )

  joint_mean <- make_logistic_joint_mean(colMeans(theta_init, na.rm = TRUE))
  t_joint <- c(index, index)
  pheno_joint <- rbind(pheno_env1, pheno_env2)
  resid_cov <- list(
    kind = if (identical(cov_model, "correlated")) {
      "sad1_shared_phi_separate_gamma_correlated"
    } else {
      "sad1_shared_phi_separate_gamma"
    },
    n_time_env = length(index),
    phi_upper = if (identical(phi_mode, "fixed_one")) 1 else 0.999,
    fixed_phi = if (identical(phi_mode, "fixed_one")) 1 else NULL,
    environment_order = c("env1", "env2"),
    rho_upper = 0.95
  )
  if (residual$kind != "sad1") {
    resid_cov <- residual_fit_start(
      prepare_joint_residual(residual, index, pheno_env1, pheno_env2, cov_model),
      residual, index
    )
    var_init <- list(tau2 = var_init$tau2, resid_par = resid_cov$start)
  }
  random_cov <- if (kinship_cov == "unstructured") full_genetic_spec(6L) else list(
    kind = "diagonal",
    pairs = cbind(seq_len(3L), 3L + seq_len(3L)),
    rho_upper = 0.95,
    environment_order = c("env1", "env2")
  )

  if (penalty > 0) random_cov$logdet_penalty <- as.numeric(penalty)
  if (isTRUE(verbose)) {
    message("Refitting the stacked observations with the joint two-environment REML likelihood.")
    if (penalty > 0) message("Subtracting ", penalty, " * log|Cor(G)| from negative REML.")
  }
  joint_args <- c(list(
    pheno = pheno_joint,
    t = t_joint,
    Q = Q,
    K = K,
    mean = joint_mean,
    include_intercept = include_intercept,
    max_outer = max_outer,
    max_reml_optim = max_reml_optim,
    tol_theta = tol_theta,
    tol_ml = tol_ml,
    relative_theta = TRUE,
    convergence_metric = "profile_fixed_effects",
    theta_quantile = 0.99,
    theta_max_multiplier = 10,
    tol_curve = tol_curve,
    theta_init = theta_init,
    var_init = var_init,
    damp_alpha = damp_alpha,
    solver = solver,
    reml_engine = "henderson",
    resid_cov = resid_cov,
    random_cov = random_cov,
    verbose = verbose,
    fix_tau3 = FALSE,
    tau2_upper = rep(tau2_upper_env, 2L)
  ), dots)
  fit <- do.call(qkfunmap_null, joint_args)
  fit$residual_selection <- selection
  fit$residual_name <- if (phi_mode == "fixed_one") "sad1_fixed_one" else residual$name
  if (is_extended_residual(resid_cov)) {
    fit$residual_parameters <- residual_decode(resid_cov, fit$resid_par)
  } else {
    fit$residual_parameters <- c(variance1 = unname(fit$gamma[1]^2),
                                 variance2 = unname(fit$gamma[2]^2),
                                 rho_env = unname(fit$resid_rho %||% 0), phi = unname(fit$phi))
  }
  fit$engine <- engine
  fit$mean <- joint_mean
  fit$base_mean <- base_mean
  fit$pheno_env1 <- pheno_env1
  fit$pheno_env2 <- pheno_env2
  fit$pheno_joint <- pheno_joint
  fit$index <- index
  fit$t_joint <- t_joint
  fit$cov_model <- cov_model
  fit$phi_mode <- phi_mode
  fit$phi_fixed <- identical(phi_mode, "fixed_one")
  fit$kinship_cov <- kinship_cov
  fit$random_cov <- random_cov
  if (penalty > 0) fit$genetic_logdet_penalty <- as.numeric(penalty)
  fit$start <- start
  fit$separate_fits <- list(env1 = fit_env1, env2 = fit_env2)
  fit$geno <- geno
  fit$sample_ids <- aligned$sample_ids
  fit$sample_audit <- aligned$sample_audit
  fit$input_orientation <- aligned$orientation
  fit$total_outer_iterations <- fit$n_iter
  class(fit) <- unique(c("mixfunmap_joint_fit", "mixfunmap_fit", class(fit)))
  fit
}

joint_curve_reconstruction <- function(b_hat, Xfix, mean_fun, index) {
  mean_fun <- validate_mean_fun(mean_fun)
  Xfix <- as.matrix(Xfix)
  mask <- validate_fixed_effect_mask(NULL, Xfix, mean_fun)
  b_full <- expand_fixed_effect_coefficients(b_hat, mask, Xfix, mean_fun)
  B <- vec_to_B(b_full, ncol(Xfix), mean_fun$npar)
  snp_row <- match("SNP", colnames(Xfix))
  if (is.na(snp_row)) stop("Xfix must contain SNP.", call. = FALSE)
  X0 <- Xfix
  X0[, snp_row] <- 0
  theta0 <- X0 %*% B
  beta <- B[snp_row, ]
  curves <- lapply(0:1, function(g) {
    env1 <- Reduce(`+`, lapply(seq_len(nrow(Xfix)), function(i) {
      logistic_mu(theta0[i, 1:3] + g * beta[1:3], index)
    })) / nrow(Xfix)
    env2 <- Reduce(`+`, lapply(seq_len(nrow(Xfix)), function(i) {
      logistic_mu(theta0[i, 4:6] + g * beta[4:6], index)
    })) / nrow(Xfix)
    list(env1 = env1, env2 = env2, diff = env2 - env1)
  })
  list(
    env1_g0 = curves[[1]]$env1,
    env1_g1 = curves[[2]]$env1,
    env2_g0 = curves[[1]]$env2,
    env2_g1 = curves[[2]]$env2,
    D0 = curves[[1]]$diff,
    D1 = curves[[2]]$diff,
    plasticity_effect = curves[[2]]$diff - curves[[1]]$diff
  )
}

joint_variance_boundary <- function(fit, tolerance = 1e-4) {
  if (length(fit$random_rho) && any(abs(fit$random_rho) >=
      fit$random_cov$rho_upper * (1 - tolerance))) return(TRUE)
  if (is_extended_residual(fit$resid_cov)) {
    spec <- fit$resid_cov
    x <- fit$resid_par
    tol <- tolerance * pmax(1e-8, abs(x))
    return(any(!is.finite(c(x, fit$tau2))) ||
           any(x - spec$lower <= tol | spec$upper - x <= tol) ||
           any(fit$tau2 <= fit$tau2_lower * (1 + tolerance)) ||
           any(fit$tau2 >= fit$tau2_upper * (1 - tolerance)))
  }
  phi <- fit$phi[1]
  gamma <- fit$gamma
  tau2 <- fit$tau2
  resid_rho <- fit$resid_rho %||% numeric()
  phi_upper <- fit$resid_cov$phi_upper %||% 0.98
  phi_fixed <- !is.null(fit$resid_cov$fixed_phi)
  tau2_lower <- fit$tau2_lower %||% rep(1e-6, length(tau2))
  tau2_upper <- fit$tau2_upper %||% rep(50, length(tau2))
  resid_rho_upper <- fit$resid_cov$rho_upper %||% 0.95
  any(!is.finite(c(phi, gamma, tau2, resid_rho))) ||
    (!phi_fixed && (phi <= 1e-4 * (1 + tolerance) ||
      phi >= phi_upper * (1 - tolerance))) ||
    any(gamma <= 1e-4 * (1 + tolerance)) ||
    any(gamma >= 10 * (1 - tolerance)) ||
    any(tau2 <= tau2_lower * (1 + tolerance)) ||
    any(tau2 >= tau2_upper * (1 - tolerance)) ||
    (length(resid_rho) && abs(resid_rho) >= resid_rho_upper * (1 - tolerance))
}

validate_joint_genotype_spec <- function(genetic_model = c("binary", "additive"),
                                         genotype_levels = c(0, 1)) {
  genetic_model <- match.arg(genetic_model)
  genotype_levels <- as.numeric(genotype_levels)
  if (length(genotype_levels) != 2L || any(!is.finite(genotype_levels)) ||
      !isTRUE(all.equal(genotype_levels, c(0, 1), tolerance = 0))) {
    stop(
      "Joint scans require genotype_levels = c(0, 1); additive dosages must be scaled to [0, 1].",
      call. = FALSE
    )
  }
  list(genetic_model = genetic_model, genotype_levels = genotype_levels)
}

joint_genotype_failure <- function(snp,
                                   genetic_model = c("binary", "additive"),
                                   genotype_levels = c(0, 1),
                                   tolerance = sqrt(.Machine$double.eps)) {
  spec <- validate_joint_genotype_spec(genetic_model, genotype_levels)
  if (any(!is.finite(snp))) return("genotype must be finite")
  if (identical(spec$genetic_model, "binary")) {
    if (any(!(snp %in% spec$genotype_levels))) {
      return("binary genotype must contain only exact 0/1 calls")
    }
  } else if (any(snp < -tolerance | snp > 1 + tolerance)) {
    return("additive genotype dosage must lie in [0, 1]")
  }
  NULL
}
