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

fit_mixfunmap <- function(pheno,
                          index,
                          Q = NULL,
                          K,
                          mean = mean_sigmoid(),
                          engine = c("auto", "henderson", "dense", "cpp_dense", "R_dense"),
                          ...) {
  engine <- match.arg(engine)
  pheno <- as.matrix(pheno)
  if (missing(K) || is.null(K)) stop("K is required.", call. = FALSE)
  if (length(index) != nrow(pheno)) {
    stop("length(index) must equal nrow(pheno).", call. = FALSE)
  }

  mean_fun <- resolve_mean_fun(mean, pheno = pheno, index = index)
  solver <- mixfunmap_solver_from_engine(engine)
  dots <- list(...)
  if (identical(mean_fun$family, "lop") && is.null(dots$fix_tau3)) {
    dots$fix_tau3 <- FALSE
  }
  fit_args <- c(
    list(
      pheno = pheno,
      t = index,
      Q = Q,
      K = K,
      mean = mean_fun,
      solver = solver
    ),
    dots
  )
  fit <- do.call(qkfunmap_null, fit_args)
  fit$engine <- engine
  fit$mean <- mean_fun
  class(fit) <- unique(c("mixfunmap_fit", class(fit)))
  fit
}

scan_mixfunmap <- function(fit,
                           geno,
                           test = c("wald"),
                           p3d = TRUE,
                           ...) {
  test <- match.arg(test)
  if (!isTRUE(p3d)) {
    stop("Only P3D-style fixed variance scanning is implemented in this release.", call. = FALSE)
  }
  if (test != "wald") stop("Only Wald tests are implemented.", call. = FALSE)
  qkfunmap_scan(fit_null = fit, geno = geno, ...)
}

fit_mixfunmap_diff <- function(pheno_env1,
                               pheno_env2,
                               index,
                               Q = NULL,
                               K,
                               mean = mean_sigmoid_diff(),
                               diff_direction = "env2_minus_env1",
                               cov_model = c("sad1_sum", "sad1_shared_sum"),
                               ...) {
  if (!identical(diff_direction, "env2_minus_env1")) {
    stop("Only diff_direction = 'env2_minus_env1' is implemented.", call. = FALSE)
  }
  cov_model <- match.arg(cov_model)
  pheno_env1 <- as.matrix(pheno_env1)
  pheno_env2 <- as.matrix(pheno_env2)
  if (!all(dim(pheno_env1) == dim(pheno_env2))) {
    stop("pheno_env1 and pheno_env2 must have the same dimensions.", call. = FALSE)
  }
  if (length(index) != nrow(pheno_env1)) {
    stop("length(index) must equal nrow(pheno_env1).", call. = FALSE)
  }
  if (missing(K) || is.null(K)) stop("K is required.", call. = FALSE)

  mean_fun <- resolve_diff_mean_fun(
    mean = mean,
    pheno_env1 = pheno_env1,
    pheno_env2 = pheno_env2,
    index = index
  )
  pheno_diff <- if (diff_direction == "env2_minus_env1") {
    pheno_env2 - pheno_env1
  } else {
    pheno_env1 - pheno_env2
  }

  dots <- list(...)
  dots$fix_tau3 <- dots$fix_tau3 %||% FALSE
  fit_args <- c(
    list(
      pheno = pheno_diff,
      t = index,
      Q = Q,
      K = K,
      mean = mean_fun,
      solver = "R_dense",
      resid_cov = list(kind = cov_model)
    ),
    dots
  )
  fit <- do.call(qkfunmap_null, fit_args)
  fit$engine <- "R_dense"
  fit$mean <- mean_fun
  fit$pheno_env1 <- pheno_env1
  fit$pheno_env2 <- pheno_env2
  fit$pheno_diff <- pheno_diff
  fit$diff_direction <- diff_direction
  fit$cov_model <- cov_model
  class(fit) <- unique(c("mixfunmap_diff_fit", "mixfunmap_fit", class(fit)))
  fit
}

select_scan_row <- function(scan, snp = "top") {
  beta <- as.matrix(scan$beta)
  if (!nrow(beta)) stop("scan has no SNP results.", call. = FALSE)
  if (identical(snp, "top")) {
    p <- as.numeric(beta[, "pval"])
    ok <- is.finite(p)
    if (!any(ok)) stop("scan has no finite p-values.", call. = FALSE)
    return(which(ok)[which.min(p[ok])])
  }
  if (is.numeric(snp)) {
    idx <- as.integer(snp[1])
    if (idx < 1 || idx > nrow(beta)) stop("snp index is out of range.", call. = FALSE)
    return(idx)
  }
  idx <- match(as.character(snp[1]), rownames(beta))
  if (is.na(idx)) stop("snp was not found in scan row names.", call. = FALSE)
  idx
}

trapz_mixfunmap <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2) return(NA_real_)
  o <- order(x)
  x <- x[o]
  y <- y[o]
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

estimate_effect <- function(scan,
                            snp = "top",
                            index = NULL,
                            theta_ref = NULL,
                            method = c("difference", "jacobian")) {
  method <- match.arg(method)
  if (is.null(scan$fit_null)) stop("scan must contain fit_null.", call. = FALSE)
  fit <- scan$fit_null
  mean_fun <- fit$mean %||% mean_gompertz()
  mean_fun <- validate_mean_fun(mean_fun)
  if (is.null(index)) index <- fit$t
  if (is.null(index)) stop("index is required.", call. = FALSE)

  row_idx <- select_scan_row(scan, snp = snp)
  beta_row <- as.matrix(scan$beta)[row_idx, , drop = FALSE]
  beta_names <- paste0("beta", mean_fun$par_names)
  missing_beta <- beta_names[!(beta_names %in% colnames(beta_row))]
  if (length(missing_beta)) {
    stop("scan result is missing beta columns: ", paste(missing_beta, collapse = ", "), call. = FALSE)
  }
  beta <- as.numeric(beta_row[1, beta_names])
  names(beta) <- mean_fun$par_names

  if (is.null(theta_ref)) {
    theta_ref <- colMeans(as.matrix(fit$theta), na.rm = TRUE)
  }
  theta_ref <- as.numeric(theta_ref)
  if (length(theta_ref) != mean_fun$npar) {
    stop("theta_ref length must equal the number of mean-function parameters.", call. = FALSE)
  }

  if (identical(mean_fun$family, "sigmoid_diff")) {
    comps <- if (method == "jacobian") {
      th <- split_diff_theta(theta_ref)
      be <- split_diff_theta(beta)
      base_mean <- mean_fun$base_mean
      env1 <- as.numeric(base_mean$jac(th$env1, index) %*% be$env1)
      env2 <- as.numeric(base_mean$jac(th$env2, index) %*% be$env2)
      list(env1 = env1, env2 = env2, diff = env2 - env1)
    } else {
      mean_fun$component_effect(theta_ref, beta, index)
    }
    curve <- do.call(rbind, lapply(names(comps), function(component) {
      data.frame(index = index, effect = comps[[component]], component = component)
    }))
    diff_curve <- curve[curve$component == "diff", , drop = FALSE]
    peak_idx <- if (all(!is.finite(diff_curve$effect))) NA_integer_ else which.max(abs(diff_curve$effect))
    out <- list(
      snp = rownames(scan$beta)[row_idx] %||% as.character(row_idx),
      snp_index = row_idx,
      mean = mean_fun,
      beta = beta,
      theta_ref = theta_ref,
      effect_curve = curve,
      effect_env1 = comps$env1,
      effect_env2 = comps$env2,
      effect_diff = comps$diff,
      peak_effect = if (is.na(peak_idx)) NA_real_ else diff_curve$effect[peak_idx],
      peak_index = if (is.na(peak_idx)) NA_real_ else diff_curve$index[peak_idx],
      signed_auc = trapz_mixfunmap(index, comps$diff),
      abs_auc = trapz_mixfunmap(index, abs(comps$diff)),
      method = method,
      pvalue = as.numeric(beta_row[1, "pval"] %||% NA_real_)
    )
    class(out) <- c("mixfunmap_effect", "list")
    return(out)
  }

  if (method == "difference") {
    effect <- mean_fun$mu(theta_ref + beta, index) - mean_fun$mu(theta_ref, index)
  } else {
    effect <- as.numeric(mean_fun$jac(theta_ref, index) %*% beta)
  }

  peak_idx <- if (all(!is.finite(effect))) NA_integer_ else which.max(abs(effect))
  curve <- data.frame(index = index, effect = effect)
  out <- list(
    snp = rownames(scan$beta)[row_idx] %||% as.character(row_idx),
    snp_index = row_idx,
    mean = mean_fun,
    beta = beta,
    theta_ref = theta_ref,
    effect_curve = curve,
    peak_effect = if (is.na(peak_idx)) NA_real_ else effect[peak_idx],
    peak_index = if (is.na(peak_idx)) NA_real_ else index[peak_idx],
    signed_auc = trapz_mixfunmap(index, effect),
    abs_auc = trapz_mixfunmap(index, abs(effect)),
    method = method,
    pvalue = as.numeric(beta_row[1, "pval"] %||% NA_real_)
  )
  class(out) <- c("mixfunmap_effect", "list")
  out
}

plot_fit <- function(fit,
                     samples = NULL,
                     observed_col = "grey70",
                     fitted_col = "#1f77b4",
                     add_mean = TRUE,
                     ...) {
  mean_fun <- fit$mean %||% mean_gompertz()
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

plot_diff_fit <- function(fit,
                          samples = NULL,
                          observed_col = "grey70",
                          fitted_col = "#1f77b4",
                          ...) {
  if (!inherits(fit, "mixfunmap_diff_fit")) {
    stop("plot_diff_fit() requires an object returned by fit_mixfunmap_diff().", call. = FALSE)
  }
  mean_fun <- fit$mean
  index <- fit$t
  pheno_env1 <- fit$pheno_env1
  pheno_env2 <- fit$pheno_env2
  pheno_diff <- fit$pheno_diff
  if (is.null(samples)) samples <- seq_len(min(ncol(pheno_env1), 20L))
  samples <- samples[samples >= 1 & samples <= ncol(pheno_env1)]
  sample_names <- colnames(pheno_env1) %||% paste0("sample", seq_len(ncol(pheno_env1)))

  obs_mat <- list(env1 = pheno_env1, env2 = pheno_env2, diff = pheno_diff)
  obs_df <- do.call(rbind, lapply(names(obs_mat), function(component) {
    data.frame(
      index = rep(index, times = length(samples)),
      sample = rep(sample_names[samples], each = length(index)),
      value = as.numeric(obs_mat[[component]][, samples, drop = FALSE]),
      component = component,
      type = "Observed",
      stringsAsFactors = FALSE
    )
  }))

  fit_df <- do.call(rbind, lapply(samples, function(i) {
    comps <- mean_fun$component_mu(fit$theta[i, ], index)
    do.call(rbind, lapply(names(comps), function(component) {
      data.frame(
        index = index,
        sample = sample_names[i],
        value = comps[[component]],
        component = component,
        type = "Fitted",
        stringsAsFactors = FALSE
      )
    }))
  }))

  ggplot2::ggplot() +
    ggplot2::geom_line(
      data = obs_df,
      ggplot2::aes(x = .data$index, y = .data$value, group = .data$sample),
      colour = observed_col,
      linewidth = 0.35,
      alpha = 0.6
    ) +
    ggplot2::geom_line(
      data = fit_df,
      ggplot2::aes(x = .data$index, y = .data$value, group = .data$sample),
      colour = fitted_col,
      linewidth = 0.55,
      alpha = 0.9
    ) +
    ggplot2::facet_wrap(~component, scales = "free_y") +
    ggplot2::labs(x = "Index", y = "Phenotype / difference")
}

plot_qq <- function(scan,
                    require_converged = FALSE,
                    ...) {
  p <- extract_scan_pvals(scan, require_converged = require_converged)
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
                           ...) {
  beta <- as.data.frame(scan$beta)
  if (!("pval" %in% names(beta))) stop("scan beta table has no pval column.", call. = FALSE)
  p <- as.numeric(beta$pval)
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

plot_effect <- function(effect,
                        ...) {
  curve <- effect$effect_curve
  if ("component" %in% names(curve)) {
    ggplot2::ggplot(curve, ggplot2::aes(x = .data$index, y = .data$effect, colour = .data$component)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey70", linetype = 2) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::labs(x = "Index", y = "Dynamic effect", colour = "Component")
  } else {
    ggplot2::ggplot(curve, ggplot2::aes(x = .data$index, y = .data$effect)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey70", linetype = 2) +
      ggplot2::geom_line(linewidth = 0.8, colour = "#1f77b4") +
      ggplot2::labs(x = "Index", y = "Dynamic effect")
  }
}

plot_effect_heatmap <- function(effect_list,
                                value = c("effect", "abs_effect")) {
  value <- match.arg(value)
  if (inherits(effect_list, "mixfunmap_effect")) effect_list <- list(effect_list)
  if (!is.list(effect_list) || !length(effect_list)) {
    stop("effect_list must be a mixfunmap_effect object or a non-empty list of them.", call. = FALSE)
  }
  df <- do.call(rbind, lapply(seq_along(effect_list), function(i) {
    eff <- effect_list[[i]]
    curve <- eff$effect_curve
    if ("component" %in% names(curve)) {
      curve <- curve[curve$component %in% c("diff", "effect"), , drop = FALSE]
      if (!nrow(curve)) curve <- eff$effect_curve
    }
    data.frame(
      snp = eff$snp %||% paste0("effect", i),
      index = curve$index,
      effect = curve$effect,
      stringsAsFactors = FALSE
    )
  }))
  df$fill_value <- if (value == "abs_effect") abs(df$effect) else df$effect
  ggplot2::ggplot(df, ggplot2::aes(x = .data$index, y = .data$snp, fill = .data$fill_value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
    ggplot2::labs(x = "Index", y = "SNP", fill = value)
}
