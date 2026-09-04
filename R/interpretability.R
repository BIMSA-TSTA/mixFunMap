resolve_interpretability_scan <- function(scan) {
  if (is.list(scan) && is.null(scan$fit_null) && !is.null(scan$scan)) {
    scan <- scan$scan
  }
  if (is.null(scan$fit_null) || is.null(scan$beta)) {
    stop("scan must contain fit_null and beta.", call. = FALSE)
  }
  if (inherits(scan, "mixfunmap_joint_scan") ||
      inherits(scan$fit_null, "mixfunmap_joint_fit")) {
    stop(
      "estimate_genotype_curves() currently supports single-trajectory and difference-trajectory scans, not joint scans.",
      call. = FALSE
    )
  }
  scan
}

resolve_interpretability_markers <- function(scan, snp) {
  beta <- as.matrix(scan$beta)
  if (!nrow(beta)) stop("scan has no marker results.", call. = FALSE)
  marker_ids <- rownames(beta)
  if (is.null(marker_ids) || anyNA(marker_ids) || any(!nzchar(marker_ids))) {
    stop("scan$beta must have unique, non-empty marker row names.", call. = FALSE)
  }
  if (anyDuplicated(marker_ids)) {
    stop("scan$beta marker row names must be unique.", call. = FALSE)
  }

  if (length(snp) == 1L && identical(snp, "top")) {
    if (!("pval" %in% colnames(beta))) {
      stop("scan$beta does not contain pval.", call. = FALSE)
    }
    p <- as.numeric(beta[, "pval"])
    valid <- is.finite(p) & p > 0 & p <= 1
    if (!any(valid)) stop("scan has no finite marker p-values.", call. = FALSE)
    return(marker_ids[which(valid)[which.min(p[valid])]])
  }

  if (is.numeric(snp)) {
    index <- as.integer(snp)
    if (!length(index) || anyNA(index) || any(index < 1L | index > nrow(beta))) {
      stop("snp contains an out-of-range marker index.", call. = FALSE)
    }
    return(marker_ids[index])
  }

  snp <- as.character(snp)
  if (!length(snp) || anyNA(snp) || any(!nzchar(snp))) {
    stop("snp must contain one or more non-empty marker names.", call. = FALSE)
  }
  if (anyDuplicated(snp)) stop("snp marker names must be unique.", call. = FALSE)
  missing <- setdiff(snp, marker_ids)
  if (length(missing)) {
    stop(
      "Markers not found in scan$beta: ",
      paste(utils::head(missing, 5L), collapse = ", "),
      call. = FALSE
    )
  }
  snp
}

align_interpretability_genotypes <- function(x, marker_ids, sample_ids,
                                              label, allow_missing) {
  if (is.null(dim(x))) {
    if (length(marker_ids) != 1L) {
      stop(label, " must be a marker-by-sample matrix for multiple markers.",
           call. = FALSE)
    }
    sample_names <- names(x)
    x <- matrix(as.numeric(x), nrow = 1L)
    rownames(x) <- marker_ids
    if (!is.null(sample_names)) colnames(x) <- sample_names
  }
  x <- as.matrix(x)
  suppressWarnings(storage.mode(x) <- "double")
  if (is.null(rownames(x)) || is.null(colnames(x))) {
    stop(label, " must have marker row names and sample column names.",
         call. = FALSE)
  }
  if (anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) {
    stop(label, " marker and sample IDs must be unique.", call. = FALSE)
  }
  missing_markers <- setdiff(marker_ids, rownames(x))
  missing_samples <- setdiff(sample_ids, colnames(x))
  if (length(missing_markers)) {
    stop(label, " is missing markers: ",
         paste(utils::head(missing_markers, 5L), collapse = ", "),
         call. = FALSE)
  }
  if (length(missing_samples)) {
    stop(label, " is missing fitted samples: ",
         paste(utils::head(missing_samples, 5L), collapse = ", "),
         call. = FALSE)
  }
  x <- x[marker_ids, sample_ids, drop = FALSE]
  if (any(is.infinite(x))) stop(label, " contains infinite values.", call. = FALSE)
  if (!allow_missing && anyNA(x)) stop(label, " contains missing values.", call. = FALSE)
  x
}

interpretability_var_init <- function(fit) {
  resid_kind <- fit$resid_cov$kind %||% "sad1"
  if (identical(resid_kind, "sad1_sum")) {
    out <- list(
      phi = fit$phi[1L], gamma = fit$gamma[1L],
      phi1 = fit$phi[1L], gamma1 = fit$gamma[1L],
      phi2 = fit$phi[2L], gamma2 = fit$gamma[2L],
      tau2 = fit$tau2
    )
  } else {
    out <- list(phi = fit$phi, gamma = fit$gamma, tau2 = fit$tau2)
  }
  if (!is.null(fit$resid_rho)) out$resid_rho <- fit$resid_rho
  if (!is.null(fit$random_rho)) out$random_rho <- fit$random_rho
  out
}

refit_interpretability_marker <- function(fit, genotype, effect_parameters,
                                           max_outer_snp, tol_theta,
                                           damp_alpha, verbose) {
  mean_fun <- validate_mean_fun(fit$mean %||% mean_logistic())
  Xfix <- make_Xfix(
    snp_vec = genotype,
    Q = fit$Q,
    n = length(genotype),
    include_intercept = isTRUE(fit$include_intercept)
  )
  fixed_effect_mask <- make_snp_fixed_effect_mask(
    Xfix, mean_fun, effect_parameters
  )
  if (!is_snp_fixed_effect_estimable(Xfix)) {
    stop("The selected marker is not estimable with the fitted nuisance covariates.",
         call. = FALSE)
  }

  fit_alt <- fit_curve_param_LMM(
    pheno = fit$pheno,
    t = fit$t,
    Xfix = Xfix,
    K = fit$K,
    max_outer = max_outer_snp,
    tol_theta = tol_theta,
    fix_var = TRUE,
    var_init = interpretability_var_init(fit),
    theta_init = fit$theta,
    verbose = verbose,
    damp_alpha = damp_alpha,
    fix_tau3 = fit$fix_tau3 %||% FALSE,
    solver = fit$solver %||% "henderson",
    mean_fun = mean_fun,
    resid_cov = fit$resid_cov %||% NULL,
    random_cov = fit$random_cov %||% NULL,
    fixed_effect_mask = fixed_effect_mask
  )
  if (!isTRUE(fit_alt$usable)) {
    stop("The selected-marker fixed-variance refit was not usable.", call. = FALSE)
  }

  mask <- validate_fixed_effect_mask(
    fit_alt$fixed_effect_mask %||% fixed_effect_mask, Xfix, mean_fun
  )
  b_full <- expand_fixed_effect_coefficients(
    fit_alt$b_hat, mask, Xfix, mean_fun
  )
  B <- vec_to_B(b_full, c = ncol(Xfix), p = mean_fun$npar)
  snp_row <- match("SNP", colnames(Xfix))
  beta <- as.numeric(B[snp_row, ])
  names(beta) <- mean_fun$par_names

  Xbackground <- Xfix
  Xbackground[, snp_row] <- 0
  random_effect <- matrix(
    fit_alt$u_hat,
    nrow = nrow(Xfix), ncol = mean_fun$npar,
    byrow = TRUE
  )
  background_theta <- Xbackground %*% B + random_effect
  colnames(background_theta) <- mean_fun$par_names

  list(
    fit = fit_alt,
    beta = beta,
    background_theta = background_theta
  )
}

infer_genotype_levels <- function(hardcall) {
  hardcall <- hardcall[is.finite(hardcall)]
  integer_calls <- hardcall[abs(hardcall - round(hardcall)) <= 1e-8]
  levels <- sort(unique(as.numeric(integer_calls)))
  if (length(levels) < 2L) {
    stop("At least two observed integer genotype classes are required.",
         call. = FALSE)
  }
  levels
}

#' Estimate Q+K-standardized genotype curves for selected markers
#'
#' Reconstructs genotype-specific trajectories without changing the fitted
#' genome-wide scan. The default `background = "refit"` performs a
#' selected-marker P3D fixed-variance refit, retaining the null-model variance
#' parameters and the original Q and K matrices. Counterfactual genotype
#' levels are then applied to every fitted sample background before averaging.
#' `background = "null_centered"` is a faster approximation based on the
#' fitted null-model sample parameters and the scan coefficient.
#'
#' @param scan A `mixfunmap_scan` object, or a result wrapper containing one in
#'   `scan`.
#' @param geno Marker-by-sample dosage matrix used by mixFunMap. It is required
#'   unless retained in `scan$fit_null$geno`.
#' @param snp Marker names, marker indices, or `"top"`.
#' @param hardcall Optional marker-by-sample hard-call matrix used only for
#'   genotype classes, frequencies, and observed summaries. Missing calls are
#'   allowed. When omitted, `geno` is used.
#' @param index Optional prediction index; defaults to the fitted index.
#' @param genotype_levels Optional numeric genotype levels. By default the
#'   observed integer hard-call classes are used separately for each marker.
#' @param background Either a selected-marker fixed-variance `"refit"` or the
#'   `"null_centered"` approximation.
#' @param max_outer_snp,tol_theta,damp_alpha,verbose Controls passed only to the
#'   selected-marker refit; they do not alter the saved scan or null fit.
#' @param require_converged Whether a selected-marker refit must satisfy the
#'   nonlinear outer convergence criterion. The default stops before returning
#'   interpretability curves from an unconverged refit. When `FALSE`, the
#'   function emits a warning and records the status in `diagnostics`.
#' @param retain_individual Whether to retain every sample-background
#'   counterfactual curve, required by conditional `estimate_genetic_sd()`.
#'
#' @return A `mixfunmap_genotype_curves` object containing population curves,
#'   individual counterfactual curves, genotype frequencies, marker effects,
#'   and refit diagnostics.
estimate_genotype_curves <- function(
    scan,
    geno = NULL,
    snp = "top",
    hardcall = NULL,
    index = NULL,
    genotype_levels = NULL,
    background = c("refit", "null_centered"),
    max_outer_snp = 40L,
    tol_theta = 1e-2,
    damp_alpha = NULL,
    verbose = FALSE,
    require_converged = TRUE,
    retain_individual = TRUE) {
  background <- match.arg(background)
  scan <- resolve_interpretability_scan(scan)
  fit <- scan$fit_null
  mean_fun <- validate_mean_fun(fit$mean %||% mean_logistic())
  marker_ids <- resolve_interpretability_markers(scan, snp)

  sample_ids <- fit$sample_ids %||% colnames(fit$pheno) %||% rownames(fit$theta)
  if (is.null(sample_ids) || length(sample_ids) != ncol(fit$pheno)) {
    stop("The fitted model does not contain usable sample IDs.", call. = FALSE)
  }
  if (is.null(geno)) geno <- fit$geno
  if (is.null(geno)) stop("geno is required for genotype-curve estimation.",
                          call. = FALSE)
  geno <- align_interpretability_genotypes(
    geno, marker_ids, sample_ids, "geno", allow_missing = FALSE
  )
  if (is.null(hardcall)) hardcall <- geno
  hardcall <- align_interpretability_genotypes(
    hardcall, marker_ids, sample_ids, "hardcall", allow_missing = TRUE
  )

  if (is.null(index)) index <- fit$t
  index <- as.numeric(index)
  if (!length(index) || any(!is.finite(index))) {
    stop("index must contain finite prediction points.", call. = FALSE)
  }
  max_outer_snp <- as.integer(max_outer_snp)[1L]
  tol_theta <- as.numeric(tol_theta)[1L]
  if (!is.finite(max_outer_snp) || max_outer_snp < 1L) {
    stop("max_outer_snp must be a positive integer.", call. = FALSE)
  }
  if (!is.finite(tol_theta) || tol_theta <= 0) {
    stop("tol_theta must be positive.", call. = FALSE)
  }
  if (is.null(damp_alpha)) damp_alpha <- fit$damp_alpha %||% 0.2
  damp_alpha <- as.numeric(damp_alpha)[1L]
  if (!is.finite(damp_alpha) || damp_alpha <= 0 || damp_alpha > 1) {
    stop("damp_alpha must be in (0, 1].", call. = FALSE)
  }
  if (length(require_converged) != 1L || is.na(require_converged)) {
    stop("require_converged must be TRUE or FALSE.", call. = FALSE)
  }
  require_converged <- isTRUE(require_converged)

  effect_parameters <- scan$test_spec$effect_parameters %||% mean_fun$par_names
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, effect_parameters
  )
  beta_matrix <- as.matrix(scan$beta)
  beta_columns <- paste0("beta", mean_fun$par_names)
  if (!all(beta_columns %in% colnames(beta_matrix))) {
    stop("scan$beta is missing one or more mean-parameter coefficients.",
         call. = FALSE)
  }

  population_rows <- individual_rows <- frequency_rows <- beta_rows <- list()
  diagnostic_rows <- list()
  population_index <- individual_index <- frequency_index <- beta_index <- 0L
  diagnostic_index <- 0L

  for (marker in marker_ids) {
    dosage <- as.numeric(geno[marker, ])
    calls <- as.numeric(hardcall[marker, ])
    levels_marker <- if (is.null(genotype_levels)) {
      infer_genotype_levels(calls)
    } else {
      levels_requested <- sort(unique(as.numeric(genotype_levels)))
      if (!length(levels_requested) || any(!is.finite(levels_requested))) {
        stop("genotype_levels must contain finite unique values.", call. = FALSE)
      }
      levels_requested
    }
    counts <- vapply(
      levels_marker,
      function(level) sum(is.finite(calls) & abs(calls - level) <= 1e-8),
      integer(1)
    )
    if (sum(counts) <= 0L || sum(counts > 0L) < 2L) {
      stop("Marker ", marker, " has fewer than two observed genotype classes.",
           call. = FALSE)
    }
    weights <- counts / sum(counts)

    scan_beta <- as.numeric(beta_matrix[marker, beta_columns])
    names(scan_beta) <- mean_fun$par_names
    if (any(!is.finite(scan_beta))) {
      stop("Marker ", marker, " has non-finite scan coefficients.",
           call. = FALSE)
    }

    if (identical(background, "refit")) {
      refit <- refit_interpretability_marker(
        fit = fit,
        genotype = dosage,
        effect_parameters = effect_parameters,
        max_outer_snp = max_outer_snp,
        tol_theta = tol_theta,
        damp_alpha = damp_alpha,
        verbose = verbose
      )
      beta <- refit$beta
      background_theta <- refit$background_theta
      refit_converged <- isTRUE(refit$fit$converged)
      refit_usable <- isTRUE(refit$fit$usable)
      refit_iterations <- refit$fit$n_iter %||% NA_integer_
      if (!refit_converged) {
        convergence_message <- paste0(
          "Selected-marker refit for ", marker,
          " did not satisfy the outer convergence criterion after ",
          refit_iterations, " iterations."
        )
        if (require_converged) {
          stop(convergence_message, call. = FALSE)
        }
        warning(convergence_message, call. = FALSE)
      }
    } else {
      beta <- scan_beta
      dosage_center <- mean(dosage)
      background_theta <- sweep(
        as.matrix(fit$theta), 2L, dosage_center * beta, FUN = "-"
      )
      refit_converged <- NA
      refit_usable <- NA
      refit_iterations <- NA_integer_
    }
    colnames(background_theta) <- mean_fun$par_names

    beta_index <- beta_index + 1L
    beta_rows[[beta_index]] <- data.frame(
      marker = marker,
      parameter = mean_fun$par_names,
      estimate = as.numeric(beta),
      scan_estimate = as.numeric(scan_beta),
      stringsAsFactors = FALSE
    )
    diagnostic_index <- diagnostic_index + 1L
    marker_pvalue <- if ("pval" %in% colnames(beta_matrix)) {
      as.numeric(beta_matrix[marker, "pval"])
    } else NA_real_
    diagnostic_rows[[diagnostic_index]] <- data.frame(
      marker = marker,
      background = background,
      refit_usable = refit_usable,
      refit_converged = refit_converged,
      refit_iterations = refit_iterations,
      max_abs_beta_difference = max(abs(beta - scan_beta)),
      pvalue = marker_pvalue,
      stringsAsFactors = FALSE
    )

    frequency_index <- frequency_index + 1L
    frequency_rows[[frequency_index]] <- data.frame(
      marker = marker,
      genotype = levels_marker,
      n_genotype = counts,
      weight = weights,
      stringsAsFactors = FALSE
    )

    for (level_index in seq_along(levels_marker)) {
      level <- levels_marker[level_index]
      theta_level <- sweep(
        background_theta, 2L, level * beta, FUN = "+"
      )
      # Parameter constraints belong to the fitted model domain. Prediction
      # points must not change the fitted parameters (for example, requesting
      # one time point must give the same value as extracting that time point
      # from a full-grid prediction).
      theta_level <- mean_fun$clip(theta_level, fit$t)
      fitted <- predict_curve_matrix(theta_level, index, mean_fun = mean_fun)
      if (any(!is.finite(fitted))) {
        stop("Non-finite counterfactual curve for marker ", marker,
             " and genotype ", level, ".", call. = FALSE)
      }

      observed <- is.finite(calls) & abs(calls - level) <= 1e-8
      same_observation_index <- length(index) == length(fit$t) &&
        isTRUE(all.equal(index, as.numeric(fit$t), tolerance = 0))
      observed_mean <- if (same_observation_index && any(observed)) {
        rowMeans(fit$pheno[, observed, drop = FALSE], na.rm = TRUE)
      } else rep(NA_real_, length(index))
      observed_se <- if (same_observation_index && sum(observed) > 1L) {
        apply(fit$pheno[, observed, drop = FALSE], 1L, stats::sd, na.rm = TRUE) /
          sqrt(sum(observed))
      } else rep(NA_real_, length(index))

      population_index <- population_index + 1L
      population_rows[[population_index]] <- data.frame(
        marker = marker,
        index = index,
        genotype = level,
        fitted = rowMeans(fitted),
        n_genotype = counts[level_index],
        weight = weights[level_index],
        observed_mean = observed_mean,
        observed_se = observed_se,
        stringsAsFactors = FALSE
      )

      if (isTRUE(retain_individual)) {
        individual_index <- individual_index + 1L
        individual_rows[[individual_index]] <- data.frame(
          marker = marker,
          sample_id = rep(sample_ids, each = length(index)),
          index = rep(index, times = length(sample_ids)),
          genotype = level,
          fitted = as.numeric(fitted),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  out <- list(
    curves = do.call(rbind, population_rows),
    individual_curves = if (isTRUE(retain_individual)) {
      do.call(rbind, individual_rows)
    } else NULL,
    genotype_frequencies = do.call(rbind, frequency_rows),
    beta = do.call(rbind, beta_rows),
    diagnostics = do.call(rbind, diagnostic_rows),
    mean = mean_fun,
    index = index,
    markers = marker_ids,
    background = background,
    effect_parameters = effect_parameters,
    sample_ids = sample_ids
  )
  rownames(out$curves) <- rownames(out$genotype_frequencies) <- NULL
  rownames(out$beta) <- rownames(out$diagnostics) <- NULL
  if (!is.null(out$individual_curves)) rownames(out$individual_curves) <- NULL
  class(out) <- c("mixfunmap_genotype_curves", "list")
  out
}

genetic_sd_one_marker <- function(curves, frequencies, method, weight_mode) {
  levels <- as.numeric(frequencies$genotype)
  positive <- frequencies$n_genotype > 0L
  levels <- levels[positive]
  frequencies <- frequencies[positive, , drop = FALSE]
  weights <- if (identical(weight_mode, "equal")) {
    rep(1 / nrow(frequencies), nrow(frequencies))
  } else {
    frequencies$weight / sum(frequencies$weight)
  }
  names(weights) <- as.character(levels)

  if (identical(method, "marginal")) {
    population <- curves$curves
    result <- lapply(sort(unique(population$index)), function(index_value) {
      d <- population[population$index == index_value &
                        population$genotype %in% levels, , drop = FALSE]
      d <- d[match(levels, d$genotype), , drop = FALSE]
      fitted <- as.numeric(d$fitted)
      weighted_mean <- sum(weights * fitted)
      variance <- sum(weights * (fitted - weighted_mean)^2)
      data.frame(
        index = index_value,
        weighted_mean = weighted_mean,
        genetic_variance = max(0, variance),
        genetic_sd = sqrt(max(0, variance)),
        stringsAsFactors = FALSE
      )
    })
    return(do.call(rbind, result))
  }

  individual <- curves$individual_curves
  if (is.null(individual)) {
    stop(
      "Conditional genetic SD requires estimate_genotype_curves(..., retain_individual = TRUE).",
      call. = FALSE
    )
  }
  sample_ids <- unique(individual$sample_id)
  result <- lapply(sort(unique(individual$index)), function(index_value) {
    d <- individual[individual$index == index_value &
                      individual$genotype %in% levels, , drop = FALSE]
    prediction <- matrix(
      NA_real_, nrow = length(sample_ids), ncol = length(levels),
      dimnames = list(sample_ids, as.character(levels))
    )
    prediction[cbind(match(d$sample_id, sample_ids),
                     match(d$genotype, levels))] <- d$fitted
    if (any(!is.finite(prediction))) {
      stop("Individual counterfactual curves are incomplete.", call. = FALSE)
    }
    weighted_mean <- as.numeric(prediction %*% weights)
    centered <- sweep(prediction, 1L, weighted_mean, FUN = "-")
    variance_i <- as.numeric((centered^2) %*% weights)
    variance <- mean(variance_i)
    data.frame(
      index = index_value,
      weighted_mean = mean(weighted_mean),
      genetic_variance = max(0, variance),
      genetic_sd = sqrt(max(0, variance)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, result)
}

#' Estimate marker-specific dynamic genetic standard deviation
#'
#' Uses genotype curves returned by `estimate_genotype_curves()`. The default
#' conditional definition computes the empirical-frequency-weighted genotype
#' variance within every fixed sample Q+K background, averages those variances
#' across backgrounds, and takes one square root at the end. The marginal
#' definition instead applies the weighted standard deviation to the
#' population-standardized genotype mean curves.
#'
#' @param genotype_curves A `mixfunmap_genotype_curves` object.
#' @param method `"conditional"` (default), `"marginal"`, or `"both"`.
#' @param weights Use observed genotype frequencies or equal genotype weights.
#'
#' @return A `mixfunmap_genetic_sd` object. Its `curve` member contains marker,
#'   index, method, weighted mean, genetic variance, and genetic standard
#'   deviation.
estimate_genetic_sd <- function(
    genotype_curves,
    method = c("conditional", "marginal", "both"),
    weights = c("observed", "equal")) {
  if (!inherits(genotype_curves, "mixfunmap_genotype_curves")) {
    stop("genotype_curves must be returned by estimate_genotype_curves().",
         call. = FALSE)
  }
  method <- match.arg(method)
  weights <- match.arg(weights)
  methods <- if (identical(method, "both")) {
    c("conditional", "marginal")
  } else method

  rows <- list()
  row_index <- 0L
  for (marker in genotype_curves$markers) {
    marker_curves <- genotype_curves
    marker_curves$curves <- genotype_curves$curves[
      genotype_curves$curves$marker == marker, , drop = FALSE
    ]
    if (!is.null(genotype_curves$individual_curves)) {
      marker_curves$individual_curves <- genotype_curves$individual_curves[
        genotype_curves$individual_curves$marker == marker, , drop = FALSE
      ]
    }
    frequency <- genotype_curves$genotype_frequencies[
      genotype_curves$genotype_frequencies$marker == marker, , drop = FALSE
    ]
    for (method_one in methods) {
      row_index <- row_index + 1L
      value <- genetic_sd_one_marker(
        marker_curves, frequency, method_one, weights
      )
      value$marker <- marker
      value$method <- method_one
      rows[[row_index]] <- value[, c(
        "marker", "index", "method", "weighted_mean",
        "genetic_variance", "genetic_sd"
      )]
    }
  }
  out <- list(
    curve = do.call(rbind, rows),
    genotype_frequencies = genotype_curves$genotype_frequencies,
    markers = genotype_curves$markers,
    method = method,
    weights = weights,
    background = genotype_curves$background
  )
  rownames(out$curve) <- NULL
  class(out) <- c("mixfunmap_genetic_sd", "list")
  out
}
