mixfunmap_solver_from_engine <- function(engine = c("auto", "henderson", "dense", "cpp_dense", "R_dense")) {
  engine <- match.arg(engine)
  switch(engine,
    auto = "henderson",
    henderson = "henderson",
    dense = "cpp_dense",
    cpp_dense = "cpp_dense",
    R_dense = "R_dense"
  )
}

mixfunmap_reml_from_engine <- function(engine = c("auto", "henderson", "dense", "cpp_dense", "R_dense")) {
  engine <- match.arg(engine)
  if (engine %in% c("auto", "henderson")) "henderson" else "dense"
}

fit_mixfunmap <- function(pheno,
                          index,
                          Q = NULL,
                          K,
                          mean = mean_logistic(),
                          engine = c("auto", "henderson", "dense", "cpp_dense", "R_dense"),
                          geno = NULL,
                          fix_tau3 = FALSE,
                          ..., optimization = c("auto", "legacy"), residual = NULL) {
  optimization <- match.arg(optimization)
  engine <- match.arg(engine)
  if (missing(K) || is.null(K)) stop("K is required.", call. = FALSE)
  aligned <- align_mixfunmap_inputs(
    phenotypes = list(pheno = pheno),
    geno = geno,
    Q = Q,
    K = K,
    index = index
  )
  pheno <- aligned$pheno
  geno <- aligned$geno
  Q <- aligned$Q
  K <- aligned$K
  index <- aligned$index

  mean_fun <- resolve_mean_fun(mean, pheno = pheno, index = index)
  solver <- mixfunmap_solver_from_engine(engine)
  reml_engine <- mixfunmap_reml_from_engine(engine)
  dots <- list(...)
  dots$solver <- NULL
  dots$reml_engine <- NULL
  dots$fix_tau3 <- NULL
  if (!is.null(dots$kinship_cov)) {
    structure_name <- genetic_structure(dots$kinship_cov)
    dots$kinship_cov <- NULL
    if (!is.null(dots$random_cov))
      stop("Specify either kinship_cov or random_cov, not both.", call. = FALSE)
    if (structure_name == "unstructured")
      dots$random_cov <- full_genetic_spec(mean_fun$npar)
  }
  selection <- NULL
  if (!is.null(residual)) {
    if (!is.null(dots$resid_cov)) stop("Use only one of residual and resid_cov.", call. = FALSE)
    if (inherits(residual, "mixfunmap_residual_auto")) {
      if ((isTRUE(fix_tau3) && mean_fun$npar >= 3L) ||
          !identical(dots$random_cov$kind %||% "diagonal", "diagonal") ||
          !is.null(dots$fixed_effect_mask)) {
        stop("Automatic screening requires the full mean design and free diagonal genetic variances.",
             call. = FALSE)
      }
      selection <- screen_aligned_residuals(
        aligned, mean_fun, residual, dots$include_intercept %||% TRUE,
        dots$tau2_lower %||% 1e-6, dots$tau2_upper %||% 50
      )
      residual <- selection$best_residual
    }
    residual <- as_residual_module(residual)
    if (isTRUE(residual$fixed_one)) stop("Fixed phi = 1 is a joint-model option.", call. = FALSE)
    if (residual$kind != "sad1") {
      dots$resid_cov <- residual_fit_start(prepare_residual(residual, index, pheno), residual, index)
    }
  }
  fit_args <- c(
    list(
      pheno = pheno,
      t = index,
      Q = Q,
      K = K,
      mean = mean_fun,
      solver = solver,
      reml_engine = reml_engine,
      fix_tau3 = fix_tau3,
      optimization = optimization
    ),
    dots
  )
  fit <- do.call(qkfunmap_null, fit_args)
  fit$residual_selection <- selection
  if (is_extended_residual(fit$resid_cov)) {
    fit$residual_parameters <- residual_decode(fit$resid_cov, fit$resid_par)
  } else if (identical(fit$resid_cov$kind %||% "sad1", "sad1")) {
    fit$residual_parameters <- c(innovation_variance = unname(fit$gamma[1L]^2),
                                 phi = unname(fit$phi[1L]))
  }
  fit$residual_name <- fit$resid_cov$name %||% fit$resid_cov$kind %||% "sad1"
  fit$engine <- engine
  fit$mean <- mean_fun
  fit$geno <- geno
  fit$sample_ids <- aligned$sample_ids
  fit$sample_audit <- aligned$sample_audit
  fit$input_orientation <- aligned$orientation
  class(fit) <- unique(c("mixfunmap_fit", class(fit)))
  fit
}

scan_mixfunmap <- function(fit,
                           geno = NULL,
                           test = c("wald", "p3d_lrt", "parameter_gxe"),
                           snp_effect_parameters = NULL,
                           snp_contrast = NULL,
                           p3d = TRUE,
                           genotype_levels = c(0, 1),
                           genetic_model = c("binary", "additive"),
                           gxe_statistics = "wald",
                           primary_gxe = "wald",
                           ..., optimization = NULL) {
  optimization <- optimization %||% fit$optimization %||% "auto"
  optimization <- match.arg(optimization, c("auto", "legacy"))
  test_was_missing <- missing(test)
  genetic_model <- match.arg(genetic_model)
  if (inherits(fit, "mixfunmap_joint_fit") && isTRUE(test_was_missing)) {
    test <- "parameter_gxe"
  } else {
    test <- match.arg(test)
  }
  if (!isTRUE(p3d)) {
    stop("Only P3D-style fixed variance scanning is implemented in this release.", call. = FALSE)
  }
  if (is.null(geno)) geno <- fit$geno
  if (is.null(geno)) {
    stop("geno is required unless it was supplied to fit_mixfunmap().", call. = FALSE)
  }
  geno <- align_genotype_to_fit(geno, fit)
  if (inherits(fit, "mixfunmap_joint_fit")) {
    if (!identical(test, "parameter_gxe")) {
      stop("Joint fits support only test = 'parameter_gxe'.", call. = FALSE)
    }
    scan <- scan_joint_gxe(
      fit = fit,
      geno = geno,
      gxe_statistics = gxe_statistics,
      primary_gxe = primary_gxe,
      genotype_levels = genotype_levels,
      genetic_model = genetic_model,
      optimization = optimization,
      ...
    )
    scan$sample_ids <- fit$sample_ids
    scan$sample_audit <- fit$sample_audit
    scan$input_orientation <- fit$input_orientation
    return(scan)
  }
  if (identical(test, "parameter_gxe")) {
    stop(test, " requires fit_mixfunmap_joint().", call. = FALSE)
  }
  scan <- qkfunmap_scan(
    fit_null = fit,
    geno = geno,
    test = test,
    snp_effect_parameters = snp_effect_parameters,
    snp_contrast = snp_contrast,
    optimization = optimization,
    ...
  )
  scan$sample_ids <- fit$sample_ids
  scan$sample_audit <- fit$sample_audit
  scan$input_orientation <- fit$input_orientation
  scan
}

plot_fit <- function(fit,
                     samples = NULL,
                     observed_col = "grey70",
                     fitted_col = "#1f77b4",
                     add_mean = TRUE,
                     ...) {
  mean_fun <- fit$mean %||% mean_logistic()
  pheno <- as.matrix(fit$pheno)
  index <- fit$t
  fitted <- predict_curve_matrix(fit$theta, index, mean_fun = mean_fun)
  if (is.null(samples)) samples <- seq_len(min(ncol(pheno), 25L))
  samples <- samples[samples >= 1 & samples <= ncol(pheno)]
  sample_names <- colnames(pheno) %||% paste0("sample", seq_len(ncol(pheno)))
  obs <- data.frame(
    index = rep(index, times = length(samples)),
    sample = rep(sample_names[samples], each = length(index)),
    value = as.numeric(pheno[, samples, drop = FALSE]),
    stringsAsFactors = FALSE
  )
  fit_df <- data.frame(
    index = rep(index, times = length(samples)),
    sample = rep(sample_names[samples], each = length(index)),
    value = as.numeric(fitted[, samples, drop = FALSE]),
    stringsAsFactors = FALSE
  )
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = obs,
      ggplot2::aes(x = .data$index, y = .data$value, group = .data$sample),
      colour = observed_col,
      linewidth = 0.35,
      alpha = 0.65
    ) +
    ggplot2::geom_line(
      data = fit_df,
      ggplot2::aes(x = .data$index, y = .data$value, group = .data$sample),
      colour = fitted_col,
      linewidth = 0.5,
      alpha = 0.9
    ) +
    ggplot2::labs(x = "Index", y = "Phenotype")
  if (isTRUE(add_mean)) {
    mean_df <- data.frame(index = index, value = rowMeans(fitted, na.rm = TRUE))
    p <- p +
      ggplot2::geom_line(
        data = mean_df,
        ggplot2::aes(x = .data$index, y = .data$value),
        colour = "black",
        linewidth = 0.9
      )
  }
  p
}

plot_joint_fit <- function(fit,
                           samples = NULL,
                           observed_col = "grey70",
                           fitted_col = "#1f77b4",
                           ...) {
  if (!inherits(fit, "mixfunmap_joint_fit")) {
    stop("plot_joint_fit() requires an object returned by fit_mixfunmap_joint().", call. = FALSE)
  }
  index <- fit$index
  if (is.null(samples)) samples <- seq_len(min(ncol(fit$pheno_env1), 20L))
  samples <- samples[samples >= 1 & samples <= ncol(fit$pheno_env1)]
  sample_names <- colnames(fit$pheno_env1) %||% paste0("sample", seq_len(ncol(fit$pheno_env1)))
  observed <- list(
    env1 = fit$pheno_env1,
    env2 = fit$pheno_env2,
    diff = fit$pheno_env2 - fit$pheno_env1
  )
  obs_df <- do.call(rbind, lapply(names(observed), function(component) {
    data.frame(
      index = rep(index, times = length(samples)),
      sample = rep(sample_names[samples], each = length(index)),
      value = as.numeric(observed[[component]][, samples, drop = FALSE]),
      component = component,
      stringsAsFactors = FALSE
    )
  }))
  fit_df <- do.call(rbind, lapply(samples, function(i) {
    components <- fit$mean$component_mu(fit$theta[i, ], index)
    do.call(rbind, lapply(names(components), function(component) {
      data.frame(
        index = index,
        sample = sample_names[i],
        value = components[[component]],
        component = component,
        stringsAsFactors = FALSE
      )
    }))
  }))
  ggplot2::ggplot() +
    ggplot2::geom_line(
      data = obs_df,
      ggplot2::aes(x = .data$index, y = .data$value, group = .data$sample),
      colour = observed_col, linewidth = 0.35, alpha = 0.6
    ) +
    ggplot2::geom_line(
      data = fit_df,
      ggplot2::aes(x = .data$index, y = .data$value, group = .data$sample),
      colour = fitted_col, linewidth = 0.55, alpha = 0.9
    ) +
    ggplot2::facet_wrap(~component, scales = "free_y") +
    ggplot2::labs(x = "Index", y = "Phenotype / difference")
}

plot_qq <- function(scan,
                    require_converged = FALSE,
                    statistic = c("primary", "wald", "lrt"),
                    ...) {
  statistic <- match.arg(statistic)
  p <- extract_scan_pvals(
    scan, require_converged = require_converged, statistic = statistic
  )
  if (!length(p)) stop("No valid p-values to plot.", call. = FALSE)
  obs <- -log10(sort(p))
  exp <- -log10(stats::ppoints(length(p)))
  df <- data.frame(expected = exp, observed = obs)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$expected, y = .data$observed)) +
    ggplot2::geom_point(size = 1.6, alpha = 0.75) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "red", linetype = 2) +
    ggplot2::labs(x = "Expected -log10(p)", y = "Observed -log10(p)")
}

plot_manhattan <- function(scan,
                           map = NULL,
                           statistic = c("primary", "wald", "lrt"),
                           ...) {
  statistic <- match.arg(statistic)
  beta <- as.data.frame(scan$beta)
  p_column <- switch(
    statistic,
    primary = "pval",
    wald = "wald_pval",
    lrt = "lrt_pval"
  )
  if (!(p_column %in% names(beta))) {
    stop("scan beta table has no ", p_column, " column.", call. = FALSE)
  }
  p <- as.numeric(beta[[p_column]])
  y <- -log10(p)
  x <- seq_along(p)
  if (!is.null(map)) {
    map <- as.data.frame(map)
    pos_col <- intersect(c("pos", "position", "bp"), names(map))[1]
    if (!is.na(pos_col) && nrow(map) >= length(p)) x <- as.numeric(map[[pos_col]][seq_along(p)])
  }
  df <- data.frame(
    marker = rownames(scan$beta) %||% as.character(seq_along(p)),
    x = x,
    logp = y,
    stringsAsFactors = FALSE
  )
  if (!is.null(map)) {
    chr_col <- intersect(c("chr", "chrom", "chromosome"), names(map))[1]
    if (!is.na(chr_col) && nrow(map) >= length(p)) df$chr <- as.factor(map[[chr_col]][seq_along(p)])
  }
  p_obj <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$logp))
  if ("chr" %in% names(df)) {
    p_obj <- p_obj + ggplot2::geom_point(ggplot2::aes(colour = .data$chr), size = 1.2, alpha = 0.8)
  } else {
    p_obj <- p_obj + ggplot2::geom_point(size = 1.2, alpha = 0.8)
  }
  p_obj + ggplot2::labs(x = "Marker", y = "-log10(p)", colour = "Chr")
}
