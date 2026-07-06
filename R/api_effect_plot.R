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
  ylim <- range(c(pheno[, samples, drop = FALSE], fitted[, samples, drop = FALSE]), finite = TRUE)
  graphics::plot(index, fitted[, samples[1]], type = "n", ylim = ylim, xlab = "Index", ylab = "Phenotype", ...)
  for (i in samples) {
    graphics::lines(index, pheno[, i], col = observed_col)
    graphics::lines(index, fitted[, i], col = fitted_col)
  }
  if (isTRUE(add_mean)) {
    graphics::lines(index, rowMeans(fitted, na.rm = TRUE), col = "black", lwd = 2)
  }
  invisible(list(index = index, fitted = fitted, samples = samples))
}

plot_qq <- function(scan,
                    require_converged = FALSE,
                    ...) {
  p <- extract_scan_pvals(scan, require_converged = require_converged)
  if (!length(p)) stop("No valid p-values to plot.", call. = FALSE)
  obs <- -log10(sort(p))
  exp <- -log10(stats::ppoints(length(p)))
  graphics::plot(exp, obs, xlab = "Expected -log10(p)", ylab = "Observed -log10(p)", ...)
  graphics::abline(0, 1, col = "red", lty = 2)
  invisible(data.frame(expected = exp, observed = obs))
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
  graphics::plot(x, y, xlab = "Marker", ylab = "-log10(p)", pch = 20, ...)
  invisible(data.frame(marker = rownames(scan$beta) %||% as.character(seq_along(p)), x = x, logp = y))
}

plot_effect <- function(effect,
                        ...) {
  curve <- effect$effect_curve
  graphics::plot(curve$index, curve$effect, type = "l", xlab = "Index", ylab = "Dynamic effect", ...)
  graphics::abline(h = 0, col = "grey70", lty = 2)
  invisible(curve)
}
