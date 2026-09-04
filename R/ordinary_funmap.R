ordinary_funmap_validate <- function(pheno, geno = NULL, index,
                                     allow_geno_missing = FALSE) {
  pheno <- as.matrix(pheno)
  index <- as.numeric(index)
  if (nrow(pheno) != length(index)) {
    stop("pheno must be index by sample.", call. = FALSE)
  }
  if (is.null(colnames(pheno))) {
    stop("pheno must have sample IDs as column names.", call. = FALSE)
  }
  if (any(!is.finite(pheno)) || any(!is.finite(index))) {
    stop("Missing or non-finite phenotype/index values are not supported.",
         call. = FALSE)
  }
  if (is.null(geno)) {
    return(list(pheno = pheno, index = index))
  }

  geno <- as.matrix(geno)
  if (ncol(pheno) != ncol(geno)) {
    stop("pheno and geno must contain the same samples.", call. = FALSE)
  }
  if (is.null(colnames(geno)) ||
      !identical(colnames(pheno), colnames(geno))) {
    stop("pheno and geno sample IDs must be present and in the same order.",
         call. = FALSE)
  }
  if (is.null(rownames(geno))) {
    stop("geno must have marker IDs as row names.", call. = FALSE)
  }
  if (any(is.infinite(geno)) || (!allow_geno_missing && anyNA(geno))) {
    stop("Missing values are not supported unless missing_genotype = 'omit'.",
         call. = FALSE)
  }
  list(pheno = pheno, geno = geno, index = index)
}

ordinary_funmap_theta_to_working <- function(theta) {
  c(log(pmax(theta[1], 1e-6)), log(pmax(theta[2], 1e-6)), theta[3])
}

ordinary_funmap_theta_from_working <- function(par) {
  c(A = exp(par[1]), K = exp(par[2]), T0 = par[3])
}

ordinary_funmap_cov_to_working <- function(phi, gamma) {
  c(
    atanh(pmin(pmax(unname(phi) / 0.98, -0.999), 0.999)),
    log(pmax(unname(gamma), 1e-8))
  )
}

ordinary_funmap_cov_from_working <- function(par) {
  c(phi = 0.98 * tanh(unname(par[1])), gamma = exp(unname(par[2])))
}

ordinary_funmap_nll_core <- function(theta, pheno, index, group_index, Sigma) {
  chol_sigma <- tryCatch(
    chol(Sigma + diag(1e-10, length(index))),
    error = function(e) NULL
  )
  if (is.null(chol_sigma)) return(.Machine$double.xmax / 100)
  fitted <- vapply(seq_len(ncol(pheno)), function(i) {
    logistic_mu(theta[group_index[i], ], index)
  }, numeric(length(index)))
  residual <- pheno - fitted
  standardized <- forwardsolve(t(chol_sigma), residual)
  n <- ncol(pheno)
  0.5 * n * length(index) * log(2 * pi) +
    n * sum(log(diag(chol_sigma))) + 0.5 * sum(standardized^2)
}

ordinary_funmap_curve_nll <- function(par, pheno, index, group_index, n_group) {
  n_theta <- 3L * n_group
  theta_working <- matrix(
    par[seq_len(n_theta)], nrow = n_group, byrow = TRUE
  )
  theta <- t(apply(
    theta_working, 1L, ordinary_funmap_theta_from_working
  ))
  cov_par <- ordinary_funmap_cov_from_working(
    par[n_theta + seq_len(2L)]
  )
  Sigma <- cov_par["gamma"]^2 * sad1_base(cov_par["phi"], length(index))
  ordinary_funmap_nll_core(theta, pheno, index, group_index, Sigma)
}

ordinary_funmap_curve_nll_fixed_cov <- function(par, pheno, index,
                                                group_index, n_group,
                                                phi, gamma) {
  theta_working <- matrix(par, nrow = n_group, byrow = TRUE)
  theta <- t(apply(
    theta_working, 1L, ordinary_funmap_theta_from_working
  ))
  Sigma <- gamma^2 * sad1_base(phi, length(index))
  ordinary_funmap_nll_core(theta, pheno, index, group_index, Sigma)
}

ordinary_funmap_additive_nll_fixed_cov <- function(par, pheno, index, dosage,
                                                   phi, gamma) {
  endpoint_working <- matrix(par, nrow = 2L, byrow = TRUE)
  endpoint_theta <- t(apply(
    endpoint_working, 1L, ordinary_funmap_theta_from_working
  ))
  weight <- dosage / 2
  fitted <- vapply(seq_along(dosage), function(i) {
    theta_i <- (1 - weight[i]) * endpoint_theta[1L, ] +
      weight[i] * endpoint_theta[2L, ]
    logistic_mu(theta_i, index)
  }, numeric(length(index)))
  Sigma <- gamma^2 * sad1_base(phi, length(index))
  chol_sigma <- tryCatch(
    chol(Sigma + diag(1e-10, length(index))),
    error = function(e) NULL
  )
  if (is.null(chol_sigma)) return(.Machine$double.xmax / 100)
  residual <- pheno - fitted
  standardized <- forwardsolve(t(chol_sigma), residual)
  n <- ncol(pheno)
  0.5 * n * length(index) * log(2 * pi) +
    n * sum(log(diag(chol_sigma))) + 0.5 * sum(standardized^2)
}

ordinary_funmap_initial_cov <- function(pheno, index, theta) {
  residual <- pheno - matrix(
    logistic_mu(theta, index),
    nrow = length(index), ncol = ncol(pheno)
  )
  gamma <- stats::sd(as.numeric(residual))
  if (!is.finite(gamma) || gamma < 1e-5) gamma <- 0.05
  lag_pairs <- cbind(
    as.numeric(residual[-nrow(residual), ]),
    as.numeric(residual[-1L, ])
  )
  phi <- suppressWarnings(stats::cor(lag_pairs[, 1], lag_pairs[, 2]))
  if (!is.finite(phi)) phi <- 0.5
  c(phi = pmin(pmax(phi, -0.9), 0.9), gamma = gamma)
}

ordinary_funmap_fit_internal <- function(pheno, index, group_index, n_group,
                                         start, maxit = 300L,
                                         reltol = 1e-8) {
  stats::optim(
    par = start, fn = ordinary_funmap_curve_nll,
    pheno = pheno, index = index, group_index = group_index,
    n_group = n_group, method = "BFGS",
    control = list(maxit = maxit, reltol = reltol)
  )
}

ordinary_funmap_fit_fixed_cov <- function(pheno, index, group_index, n_group,
                                          start, phi, gamma,
                                          maxit = 300L, reltol = 1e-8) {
  stats::optim(
    par = start, fn = ordinary_funmap_curve_nll_fixed_cov,
    pheno = pheno, index = index, group_index = group_index,
    n_group = n_group, phi = phi, gamma = gamma, method = "BFGS",
    control = list(maxit = maxit, reltol = reltol)
  )
}

ordinary_funmap_fit_additive <- function(pheno, index, dosage, start,
                                         phi, gamma, maxit = 300L,
                                         reltol = 1e-8) {
  stats::optim(
    par = start, fn = ordinary_funmap_additive_nll_fixed_cov,
    pheno = pheno, index = index, dosage = dosage,
    phi = phi, gamma = gamma, method = "BFGS",
    control = list(maxit = maxit, reltol = reltol)
  )
}

ordinary_funmap_decode_theta <- function(par, n_group) {
  working <- matrix(
    par[seq_len(3L * n_group)], nrow = n_group, byrow = TRUE
  )
  theta <- t(apply(working, 1L, ordinary_funmap_theta_from_working))
  colnames(theta) <- c("A", "K", "T0")
  theta
}

#' Fit the ordinary FunMap logistic null model
#'
#' Fits one population logistic trajectory with a SAD(1) residual covariance.
#' The fitted covariance can be reused by [scan_ordinary_funmap()] when markers
#' are scanned in chunks.
#'
#' @param pheno Numeric index-by-sample phenotype matrix.
#' @param index Numeric observation index.
#' @param maxit Maximum BFGS iterations.
#' @param reltol Relative optimization tolerance.
#' @return An object of class `ordinary_funmap_fit`.
#' @export
fit_ordinary_funmap <- function(pheno, index, maxit = 300L, reltol = 1e-8) {
  total_clock <- proc.time()[["elapsed"]]
  x <- ordinary_funmap_validate(pheno, index = index)
  pheno <- x$pheno
  index <- x$index
  theta0 <- mean_logistic()$init(pheno, index)
  cov0 <- ordinary_funmap_initial_cov(pheno, index, theta0)
  null_start <- c(
    ordinary_funmap_theta_to_working(theta0),
    ordinary_funmap_cov_to_working(cov0["phi"], cov0["gamma"])
  )
  null_fit <- tryCatch(
    ordinary_funmap_fit_internal(
      pheno, index, rep(1L, ncol(pheno)), 1L, null_start,
      maxit = maxit, reltol = reltol
    ),
    error = function(e) e
  )
  if (inherits(null_fit, "error") || !is.finite(null_fit$value)) {
    reason <- if (inherits(null_fit, "error")) {
      conditionMessage(null_fit)
    } else {
      "non-finite objective"
    }
    stop("Ordinary FunMap null model failed: ", reason, call. = FALSE)
  }
  null_cov <- ordinary_funmap_cov_from_working(utils::tail(null_fit$par, 2L))
  out <- list(
    optim = null_fit,
    theta = ordinary_funmap_theta_from_working(null_fit$par[1:3]),
    theta_working = null_fit$par[1:3],
    phi = unname(null_cov["phi"]),
    gamma = unname(null_cov["gamma"]),
    pheno = pheno,
    index = index,
    sample_ids = colnames(pheno),
    convergence = null_fit$convergence,
    converged = null_fit$convergence == 0L,
    runtime_sec = proc.time()[["elapsed"]] - total_clock,
    maxit = as.integer(maxit),
    reltol = reltol
  )
  class(out) <- c("ordinary_funmap_fit", "list")
  out
}

ordinary_funmap_wald <- function(alt_fit, n_group, index, group_index,
                                 phi, gamma) {
  empty <- c(stat = NA_real_, pval = NA_real_)
  if (!is.list(alt_fit) || n_group < 2L ||
      length(alt_fit$par) != 3L * n_group) {
    return(empty)
  }
  theta <- ordinary_funmap_decode_theta(alt_fit$par, n_group)
  Sigma <- gamma^2 * sad1_base(phi, length(index)) +
    diag(1e-10, length(index))
  chol_sigma <- tryCatch(chol(Sigma), error = function(e) NULL)
  if (is.null(chol_sigma)) return(empty)
  sigma_inv <- chol2inv(chol_sigma)
  covariance <- lapply(seq_len(n_group), function(group) {
    jacobian <- logistic_jac(theta[group, ], index)
    information <- sum(group_index == group) *
      crossprod(jacobian, sigma_inv %*% jacobian)
    chol_information <- tryCatch(chol(information), error = function(e) NULL)
    if (is.null(chol_information)) NULL else chol2inv(chol_information)
  })
  if (any(vapply(covariance, is.null, logical(1)))) return(empty)

  if (n_group == 2L) {
    delta <- as.numeric(theta[2L, ] - theta[1L, ])
    cov_delta <- covariance[[1L]] + covariance[[2L]]
    cov_delta <- 0.5 * (cov_delta + t(cov_delta))
  } else {
    delta <- unlist(lapply(2:n_group, function(group) {
      as.numeric(theta[group, ] - theta[1L, ])
    }), use.names = FALSE)
    p <- 3L
    cov_delta <- matrix(0, p * (n_group - 1L), p * (n_group - 1L))
    for (left in 2:n_group) {
      li <- ((left - 2L) * p + 1L):((left - 1L) * p)
      for (right in 2:n_group) {
        ri <- ((right - 2L) * p + 1L):((right - 1L) * p)
        cov_delta[li, ri] <- covariance[[1L]] +
          if (left == right) covariance[[left]] else 0
      }
    }
    cov_delta <- 0.5 * (cov_delta + t(cov_delta))
  }
  chol_delta <- tryCatch(chol(cov_delta), error = function(e) NULL)
  if (is.null(chol_delta)) return(empty)
  statistic <- as.numeric(crossprod(
    delta, chol2inv(chol_delta) %*% delta
  ))
  if (!is.finite(statistic) || statistic < 0) return(empty)
  df <- 3L * (n_group - 1L)
  c(stat = statistic, pval = stats::pchisq(
    statistic, df = df, lower.tail = FALSE
  ))
}

ordinary_funmap_wald_additive <- function(alt_fit, index, dosage,
                                          phi, gamma) {
  empty <- c(stat = NA_real_, pval = NA_real_)
  if (!is.list(alt_fit) || length(alt_fit$par) != 6L) return(empty)
  endpoint <- ordinary_funmap_decode_theta(alt_fit$par, 2L)
  Sigma <- gamma^2 * sad1_base(phi, length(index)) +
    diag(1e-10, length(index))
  chol_sigma <- tryCatch(chol(Sigma), error = function(e) NULL)
  if (is.null(chol_sigma)) return(empty)
  sigma_inv <- chol2inv(chol_sigma)
  information <- matrix(0, 6L, 6L)
  for (i in seq_along(dosage)) {
    weight <- dosage[i] / 2
    theta_i <- (1 - weight) * endpoint[1L, ] + weight * endpoint[2L, ]
    jac <- logistic_jac(theta_i, index)
    jac_end <- cbind((1 - weight) * jac, weight * jac)
    information <- information + crossprod(jac_end, sigma_inv %*% jac_end)
  }
  chol_information <- tryCatch(chol(information), error = function(e) NULL)
  if (is.null(chol_information)) return(empty)
  covariance <- chol2inv(chol_information)
  contrast <- cbind(-diag(3L), diag(3L))
  cov_delta <- contrast %*% covariance %*% t(contrast)
  cov_delta <- 0.5 * (cov_delta + t(cov_delta))
  chol_delta <- tryCatch(chol(cov_delta), error = function(e) NULL)
  if (is.null(chol_delta)) return(empty)
  delta <- as.numeric(endpoint[2L, ] - endpoint[1L, ])
  statistic <- as.numeric(crossprod(
    delta, chol2inv(chol_delta) %*% delta
  ))
  if (!is.finite(statistic) || statistic < 0) return(empty)
  c(stat = statistic, pval = stats::pchisq(
    statistic, df = 3L, lower.tail = FALSE
  ))
}

ordinary_funmap_marker_map <- function(geno, marker_map = NULL) {
  marker <- rownames(geno)
  if (is.null(marker_map)) {
    return(data.frame(
      marker = marker, chr = NA_character_, pos = seq_along(marker),
      stringsAsFactors = FALSE
    ))
  }
  marker_map <- as.data.frame(marker_map, stringsAsFactors = FALSE)
  required <- c("marker", "chr", "pos")
  if (!all(required %in% names(marker_map))) {
    stop("marker_map requires marker, chr, and pos.", call. = FALSE)
  }
  marker_map <- marker_map[
    match(marker, marker_map$marker), required, drop = FALSE
  ]
  if (anyNA(marker_map$marker)) {
    stop("marker_map is missing genotype markers.", call. = FALSE)
  }
  marker_map
}

ordinary_funmap_null_for_subset <- function(pheno, index, keep, null_model,
                                            maxit, reltol) {
  if (all(keep)) {
    return(list(
      fit = null_model$optim,
      value = null_model$optim$value,
      par = null_model$theta_working,
      converged = null_model$optim$convergence == 0L
    ))
  }
  fit <- tryCatch(
    ordinary_funmap_fit_fixed_cov(
      pheno[, keep, drop = FALSE], index,
      rep(1L, sum(keep)), 1L, null_model$theta_working,
      phi = null_model$phi, gamma = null_model$gamma,
      maxit = maxit, reltol = reltol
    ),
    error = function(e) e
  )
  valid <- !inherits(fit, "error") && is.finite(fit$value)
  list(
    fit = fit,
    value = if (valid) fit$value else NA_real_,
    par = if (valid) fit$par else null_model$theta_working,
    converged = valid && fit$convergence == 0L
  )
}

ordinary_funmap_effect_curves <- function(theta, groups, index) {
  if (nrow(theta) < 2L) return(data.frame())
  pairs <- utils::combn(seq_len(nrow(theta)), 2L)
  do.call(rbind, lapply(seq_len(ncol(pairs)), function(i) {
    low <- pairs[1L, i]
    high <- pairs[2L, i]
    data.frame(
      index = index,
      group_reference = groups[low],
      group_comparison = groups[high],
      contrast = paste0(groups[high], "-", groups[low]),
      effect = logistic_mu(theta[high, ], index) -
        logistic_mu(theta[low, ], index),
      stringsAsFactors = FALSE
    )
  }))
}

ordinary_funmap_invalid_row <- function(map, j, marker_clock, df, n_observed,
                                        n_used, n_missing, n_sparse,
                                        groups_used, null_converged) {
  data.frame(
    marker = map$marker[j], chr = map$chr[j], pos = map$pos[j],
    stat = NA_real_, df = as.integer(df), pval = NA_real_,
    lrt_stat = NA_real_, lrt_pval = NA_real_,
    wald_stat = NA_real_, wald_pval = NA_real_, converged = FALSE,
    runtime_sec = proc.time()[["elapsed"]] - marker_clock,
    method = "ordinary_funmap", association_test = "lrt",
    n_group = length(groups_used),
    null_converged = isTRUE(null_converged), alt_converged = FALSE,
    n_used = as.integer(n_used),
    n_omitted_missing = as.integer(n_missing),
    n_omitted_sparse = as.integer(n_sparse),
    n_group_observed = as.integer(n_observed),
    n_group_used = as.integer(length(groups_used)),
    groups_used = paste(groups_used, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

#' Scan markers with ordinary FunMap
#'
#' Fits genotype-specific logistic trajectories with a SAD(1) residual
#' covariance. The primary association test is an LRT; a Wald result is also
#' returned. Two observed genotype groups use 3 degrees of freedom and three
#' observed groups use 6 degrees of freedom.
#'
#' @param pheno Numeric index-by-sample phenotype matrix.
#' @param geno Numeric marker-by-sample genotype matrix.
#' @param index Numeric observation index.
#' @param marker_map Optional data frame with `marker`, `chr`, and `pos`.
#' @param min_group_n Minimum retained observations in a genotype group.
#' @param maxit Maximum BFGS iterations.
#' @param reltol Relative optimization tolerance.
#' @param retain_marker Marker IDs for which fitted curves are retained.
#' @param null_fit Optional object returned by [fit_ordinary_funmap()].
#' @param genetic_model Either independent genotype curves (`genotypic`) or a
#'   dosage-linear trajectory-parameter model (`additive`).
#' @param genotype_levels Permitted genotype classes for the genotypic model.
#' @param missing_genotype Error on missing calls or omit them marker-wise.
#' @param sparse_group Fail a marker with a sparse group or omit sparse groups.
#' @return A marker-level data frame with fitted-null and retained-curve
#'   information stored as attributes.
#' @export
scan_ordinary_funmap <- function(pheno,
                                 geno,
                                 index,
                                 marker_map = NULL,
                                 min_group_n = 5L,
                                 maxit = 300L,
                                 reltol = 1e-8,
                                 retain_marker = NULL,
                                 null_fit = NULL,
                                 genetic_model = c("genotypic", "additive"),
                                 genotype_levels = c(0, 1, 2),
                                 missing_genotype = c("error", "omit"),
                                 sparse_group = c("fail", "omit")) {
  genetic_model <- match.arg(genetic_model)
  missing_genotype <- match.arg(missing_genotype)
  sparse_group <- match.arg(sparse_group)
  min_group_n <- as.integer(min_group_n)
  if (length(min_group_n) != 1L || is.na(min_group_n) || min_group_n < 1L) {
    stop("min_group_n must be one positive integer.", call. = FALSE)
  }
  genotype_levels <- sort(unique(as.numeric(genotype_levels)))
  if (!length(genotype_levels) || any(!is.finite(genotype_levels))) {
    stop("genotype_levels must contain finite numeric values.", call. = FALSE)
  }

  total_clock <- proc.time()[["elapsed"]]
  x <- ordinary_funmap_validate(
    pheno, geno, index,
    allow_geno_missing = identical(missing_genotype, "omit")
  )
  pheno <- x$pheno
  geno <- x$geno
  index <- x$index
  map <- ordinary_funmap_marker_map(geno, marker_map)

  if (identical(genetic_model, "genotypic")) {
    finite_values <- unique(as.numeric(geno[is.finite(geno)]))
    invalid_values <- setdiff(finite_values, genotype_levels)
    if (length(invalid_values)) {
      stop(
        "genotypic mode accepts only genotype_levels and NA; found: ",
        paste(utils::head(sort(invalid_values), 5L), collapse = ", "),
        ". Use genetic_model = 'additive' for dosage data.",
        call. = FALSE
      )
    }
  } else {
    finite_values <- geno[is.finite(geno)]
    if (length(finite_values) &&
        (min(finite_values) < 0 || max(finite_values) > 2)) {
      stop("additive genotype dosages must lie in [0, 2].", call. = FALSE)
    }
  }

  if (is.null(null_fit)) {
    null_model <- fit_ordinary_funmap(
      pheno, index, maxit = maxit, reltol = reltol
    )
  } else {
    if (!inherits(null_fit, "ordinary_funmap_fit")) {
      stop("null_fit must be returned by fit_ordinary_funmap().",
           call. = FALSE)
    }
    if (!identical(null_fit$sample_ids, colnames(pheno)) ||
        !isTRUE(all.equal(null_fit$index, index, tolerance = 0))) {
      stop("null_fit samples/index do not match the scan inputs.", call. = FALSE)
    }
    null_model <- null_fit
  }
  null_runtime <- null_model$runtime_sec
  retained <- list()
  rows <- vector("list", nrow(geno))

  for (j in seq_len(nrow(geno))) {
    marker_clock <- proc.time()[["elapsed"]]
    g <- as.numeric(geno[j, ])
    missing <- !is.finite(g)
    base_keep <- !missing
    n_missing <- sum(missing)

    if (identical(genetic_model, "genotypic")) {
      observed <- genotype_levels[vapply(
        genotype_levels, function(level) any(g[base_keep] == level), logical(1)
      )]
      counts <- vapply(
        observed, function(level) sum(g[base_keep] == level), integer(1)
      )
      groups_used <- if (identical(sparse_group, "omit")) {
        observed[counts >= min_group_n]
      } else {
        observed
      }
      sparse_values <- if (identical(sparse_group, "omit")) {
        setdiff(observed, groups_used)
      } else {
        numeric()
      }
      sparse <- base_keep & g %in% sparse_values
      keep <- base_keep & !sparse
      n_sparse <- sum(sparse)
      fail_sparse <- identical(sparse_group, "fail") &&
        length(counts) && any(counts < min_group_n)
      df <- 3L * pmax(1L, length(groups_used) - 1L)
      if (length(groups_used) < 2L || fail_sparse) {
        rows[[j]] <- ordinary_funmap_invalid_row(
          map, j, marker_clock, df, length(observed), sum(keep),
          n_missing, n_sparse, groups_used, null_model$converged
        )
        next
      }
      g_used <- g[keep]
      group_index <- match(g_used, groups_used)
    } else {
      keep <- base_keep
      n_sparse <- 0L
      groups_used <- numeric()
      if (sum(keep) < 2L || length(unique(g[keep])) < 2L) {
        rows[[j]] <- ordinary_funmap_invalid_row(
          map, j, marker_clock, 3L, NA_integer_, sum(keep),
          n_missing, 0L, groups_used, null_model$converged
        )
        next
      }
      df <- 3L
    }

    subset_null <- ordinary_funmap_null_for_subset(
      pheno, index, keep, null_model, maxit, reltol
    )
    if (!is.finite(subset_null$value)) {
      rows[[j]] <- ordinary_funmap_invalid_row(
        map, j, marker_clock, df,
        if (identical(genetic_model, "genotypic")) length(observed) else NA_integer_,
        sum(keep), n_missing, n_sparse, groups_used, FALSE
      )
      next
    }
    pheno_used <- pheno[, keep, drop = FALSE]

    if (identical(genetic_model, "genotypic")) {
      group_theta <- lapply(seq_along(groups_used), function(k) {
        mean_logistic()$init(
          pheno_used[, group_index == k, drop = FALSE], index
        )
      })
      group_start <- unlist(lapply(
        group_theta, ordinary_funmap_theta_to_working
      ), use.names = FALSE)
      nested_start <- rep(subset_null$par, length(groups_used))
      alt_fit <- tryCatch(
        ordinary_funmap_fit_fixed_cov(
          pheno_used, index, group_index, length(groups_used), group_start,
          phi = null_model$phi, gamma = null_model$gamma,
          maxit = maxit, reltol = reltol
        ),
        error = function(e) e
      )
      retry <- inherits(alt_fit, "error") || !is.finite(alt_fit$value) ||
        alt_fit$value > subset_null$value + 1e-6
      if (retry) {
        alt_fit <- tryCatch(
          ordinary_funmap_fit_fixed_cov(
            pheno_used, index, group_index, length(groups_used), nested_start,
            phi = null_model$phi, gamma = null_model$gamma,
            maxit = maxit, reltol = reltol
          ),
          error = function(e) e
        )
      }
    } else {
      dosage <- g[keep]
      low <- dosage <= stats::median(dosage)
      if (!any(!low)) low <- dosage == min(dosage)
      endpoint_theta <- list(
        mean_logistic()$init(pheno_used[, low, drop = FALSE], index),
        mean_logistic()$init(pheno_used[, !low, drop = FALSE], index)
      )
      group_start <- unlist(lapply(
        endpoint_theta, ordinary_funmap_theta_to_working
      ), use.names = FALSE)
      nested_start <- rep(subset_null$par, 2L)
      alt_fit <- tryCatch(
        ordinary_funmap_fit_additive(
          pheno_used, index, dosage, group_start,
          phi = null_model$phi, gamma = null_model$gamma,
          maxit = maxit, reltol = reltol
        ),
        error = function(e) e
      )
      retry <- inherits(alt_fit, "error") || !is.finite(alt_fit$value) ||
        alt_fit$value > subset_null$value + 1e-6
      if (retry) {
        alt_fit <- tryCatch(
          ordinary_funmap_fit_additive(
            pheno_used, index, dosage, nested_start,
            phi = null_model$phi, gamma = null_model$gamma,
            maxit = maxit, reltol = reltol
          ),
          error = function(e) e
        )
      }
    }

    valid_alt <- !inherits(alt_fit, "error") && is.finite(alt_fit$value)
    lrt_stat <- if (valid_alt) {
      pmax(0, 2 * (subset_null$value - alt_fit$value))
    } else {
      NA_real_
    }
    lrt_pval <- if (is.finite(lrt_stat)) {
      stats::pchisq(lrt_stat, df = df, lower.tail = FALSE)
    } else {
      NA_real_
    }
    wald <- if (valid_alt && identical(genetic_model, "genotypic")) {
      ordinary_funmap_wald(
        alt_fit, length(groups_used), index, group_index,
        phi = null_model$phi, gamma = null_model$gamma
      )
    } else if (valid_alt) {
      ordinary_funmap_wald_additive(
        alt_fit, index, dosage, phi = null_model$phi, gamma = null_model$gamma
      )
    } else {
      c(stat = NA_real_, pval = NA_real_)
    }

    n_observed <- if (identical(genetic_model, "genotypic")) {
      length(observed)
    } else {
      NA_integer_
    }
    n_groups <- if (identical(genetic_model, "genotypic")) {
      length(groups_used)
    } else {
      NA_integer_
    }
    rows[[j]] <- data.frame(
      marker = map$marker[j], chr = map$chr[j], pos = map$pos[j],
      stat = lrt_stat, df = as.integer(df), pval = lrt_pval,
      lrt_stat = lrt_stat, lrt_pval = lrt_pval,
      wald_stat = unname(wald["stat"]), wald_pval = unname(wald["pval"]),
      converged = subset_null$converged && valid_alt &&
        alt_fit$convergence == 0L,
      runtime_sec = proc.time()[["elapsed"]] - marker_clock,
      method = "ordinary_funmap", association_test = "lrt",
      n_group = n_groups,
      null_converged = subset_null$converged,
      alt_converged = valid_alt && alt_fit$convergence == 0L,
      n_used = as.integer(sum(keep)),
      n_omitted_missing = as.integer(n_missing),
      n_omitted_sparse = as.integer(n_sparse),
      n_group_observed = n_observed,
      n_group_used = n_groups,
      groups_used = if (identical(genetic_model, "genotypic")) {
        paste(groups_used, collapse = ";")
      } else {
        "additive"
      },
      stringsAsFactors = FALSE
    )

    if (valid_alt && map$marker[j] %in% retain_marker) {
      theta_group <- ordinary_funmap_decode_theta(alt_fit$par, 2L)
      retained_groups <- if (identical(genetic_model, "genotypic")) {
        theta_group <- ordinary_funmap_decode_theta(
          alt_fit$par, length(groups_used)
        )
        groups_used
      } else {
        c(0, 2)
      }
      rownames(theta_group) <- as.character(retained_groups)
      curves <- ordinary_funmap_effect_curves(
        theta_group, retained_groups, index
      )
      primary_effect <- if (nrow(curves)) {
        target <- paste0(max(retained_groups), "-", min(retained_groups))
        curves$effect[curves$contrast == target]
      } else {
        rep(NA_real_, length(index))
      }
      retained[[map$marker[j]]] <- list(
        groups = retained_groups,
        theta = theta_group,
        effect_curve = primary_effect,
        effect_curves = curves,
        genetic_model = genetic_model
      )
    }
  }

  out <- do.call(rbind, rows)
  attr(out, "null_fit") <- null_model$optim
  attr(out, "ordinary_null_model") <- null_model
  attr(out, "null_phi") <- null_model$phi
  attr(out, "null_gamma") <- null_model$gamma
  attr(out, "null_runtime_sec") <- null_runtime
  attr(out, "total_runtime_sec") <- proc.time()[["elapsed"]] - total_clock
  attr(out, "retained_markers") <- retained
  attr(out, "genetic_model") <- genetic_model
  out
}
