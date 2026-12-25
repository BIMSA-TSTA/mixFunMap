gompertz_mu <- function(theta, time) {
  A <- max(theta[1], 1e-8)
  k <- max(theta[2], 1e-8)
  t0 <- theta[3]

  eta <- -k * (time - t0)
  eta <- pmin(pmax(eta, -60), 60)
  z <- exp(eta)
  A * exp(-z)
}

gompertz_jac <- function(theta, time) {
  A <- max(theta[1], 1e-8)
  k <- max(theta[2], 1e-8)
  t0 <- theta[3]

  eta <- -k * (time - t0)
  eta <- pmin(pmax(eta, -60), 60)
  z <- exp(eta)
  mu <- A * exp(-z)

  dA <- exp(-z)
  dK <- mu * (time - t0) * z
  dT0 <- -mu * k * z
  cbind(A = dA, K = dK, T0 = dT0)
}

sad1_base <- function(phi, n_time, phi_upper = 0.98) {
  phi_upper <- min(max(as.numeric(phi_upper)[1], 0.5), 10)
  phi <- min(max(phi, 1e-4), phi_upper)
  sigma <- matrix(0, n_time, n_time)
  innovation_variance <- numeric(n_time)
  innovation_variance[1] <- 1
  if (n_time > 1L) {
    for (i in 2:n_time) {
      innovation_variance[i] <- phi^2 * innovation_variance[i - 1L] + 1
    }
  }
  for (i in seq_len(n_time)) {
    for (j in i:n_time) {
      sigma[i, j] <- sigma[j, i] <- phi^(j - i) * innovation_variance[i]
    }
  }
  sigma
}

init_gompertz <- function(pheno, time) {
  mean0 <- rowMeans(pheno, na.rm = TRUE)
  finite_mean <- mean0[is.finite(mean0)]
  if (!length(finite_mean)) finite_mean <- 1
  mean0[!is.finite(mean0)] <- stats::median(finite_mean, na.rm = TRUE)

  dt <- diff(time)
  dm <- diff(mean0)
  dt[abs(dt) < 1e-10] <- NA_real_
  slope <- dm / dt
  slope[!is.finite(slope)] <- NA_real_

  A <- max(mean0, na.rm = TRUE)
  if (!is.finite(A)) A <- 1
  A <- max(A, 1e-4)

  max_slope <- max(slope, na.rm = TRUE)
  if (!is.finite(max_slope)) max_slope <- A / max(diff(range(time)), 1)
  k <- max(exp(1) * max_slope / A, 1e-4)

  slope_for_idx <- slope
  slope_for_idx[!is.finite(slope_for_idx)] <- -Inf
  idx <- which.max(slope_for_idx)
  if (!length(idx) || !is.finite(slope_for_idx[idx])) {
    idx <- max(1, floor(length(time) / 2))
  }
  idx <- min(max(idx, 1), length(time))

  next_idx <- min(idx + 1L, length(time))
  t0 <- mean(c(time[idx], time[next_idx]))
  if (!is.finite(t0)) t0 <- stats::median(time)

  c(A = A, K = k, T0 = t0)
}

validate_fixed_effect_mask <- function(fixed_effect_mask, Xfix, mean_fun) {
  mean_fun <- validate_mean_fun(mean_fun)
  Xfix <- as.matrix(Xfix)
  c_dim <- ncol(Xfix)
  p <- mean_fun$npar

  if (is.null(fixed_effect_mask)) {
    fixed_effect_mask <- matrix(TRUE, nrow = c_dim, ncol = p)
  } else {
    if (!is.matrix(fixed_effect_mask) || !is.logical(fixed_effect_mask)) {
      stop("fixed_effect_mask must be a logical matrix.", call. = FALSE)
    }
    if (!identical(dim(fixed_effect_mask), c(c_dim, p))) {
      stop(
        "fixed_effect_mask must have dimensions ncol(Xfix) x mean$npar (",
        c_dim, " x ", p, ").",
        call. = FALSE
      )
    }
    if (anyNA(fixed_effect_mask)) {
      stop("fixed_effect_mask cannot contain NA.", call. = FALSE)
    }
  }

  rownames(fixed_effect_mask) <- colnames(Xfix) %||% paste0("X", seq_len(c_dim))
  colnames(fixed_effect_mask) <- mean_fun$par_names
  if (!any(fixed_effect_mask)) {
    stop("fixed_effect_mask must retain at least one fixed-effect coefficient.", call. = FALSE)
  }
  fixed_effect_mask
}

fixed_effect_coefficient_map <- function(Xfix, mean_fun, fixed_effect_mask = NULL) {
  mean_fun <- validate_mean_fun(mean_fun)
  Xfix <- as.matrix(Xfix)
  mask <- validate_fixed_effect_mask(fixed_effect_mask, Xfix, mean_fun)
  c_dim <- ncol(Xfix)
  p <- mean_fun$npar
  out <- data.frame(
    full_index = seq_len(c_dim * p),
    covariate = rep(rownames(mask), times = p),
    parameter = rep(colnames(mask), each = c_dim),
    active = as.vector(mask),
    stringsAsFactors = FALSE
  )
  out$active_index <- NA_integer_
  out$active_index[out$active] <- seq_len(sum(out$active))
  out
}

resolve_snp_effect_parameters <- function(mean_fun, snp_effect_parameters = NULL) {
  mean_fun <- validate_mean_fun(mean_fun)
  available <- mean_fun$par_names
  if (is.null(snp_effect_parameters)) return(available)
  if (!is.character(snp_effect_parameters) || !length(snp_effect_parameters)) {
    stop("snp_effect_parameters must be NULL or a non-empty character vector.", call. = FALSE)
  }
  if (anyNA(snp_effect_parameters) || any(!nzchar(snp_effect_parameters))) {
    stop("snp_effect_parameters cannot contain NA or empty names.", call. = FALSE)
  }
  if (anyDuplicated(snp_effect_parameters)) {
    stop("snp_effect_parameters must contain unique parameter names.", call. = FALSE)
  }
  unknown <- setdiff(snp_effect_parameters, available)
  if (length(unknown)) {
    stop(
      "Unknown snp_effect_parameters: ", paste(unknown, collapse = ", "),
      ". Available parameters: ", paste(available, collapse = ", "), ".",
      call. = FALSE
    )
  }
  available[available %in% snp_effect_parameters]
}

resolve_snp_contrast <- function(mean_fun,
                                 effect_parameters,
                                 snp_contrast = NULL,
                                 tolerance = 1e-10) {
  mean_fun <- validate_mean_fun(mean_fun)
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, effect_parameters
  )
  if (is.null(snp_contrast)) return(NULL)

  if (!is.numeric(snp_contrast)) {
    stop("snp_contrast must be a numeric matrix.", call. = FALSE)
  }

  snp_contrast <- as.matrix(snp_contrast)
  storage.mode(snp_contrast) <- "double"
  if (!nrow(snp_contrast) || ncol(snp_contrast) != length(effect_parameters)) {
    stop(
      "snp_contrast must have one column per active SNP-effect parameter (",
      length(effect_parameters), ").",
      call. = FALSE
    )
  }
  if (any(!is.finite(snp_contrast))) {
    stop("snp_contrast must contain only finite values.", call. = FALSE)
  }
  contrast_rank <- qr(snp_contrast, tol = tolerance)$rank
  if (contrast_rank != nrow(snp_contrast)) {
    stop("snp_contrast rows must be linearly independent.", call. = FALSE)
  }
  if (is.null(colnames(snp_contrast))) {
    colnames(snp_contrast) <- effect_parameters
  } else if (!identical(colnames(snp_contrast), effect_parameters)) {
    stop(
      "snp_contrast columns must match the canonical active parameter order: ",
      paste(effect_parameters, collapse = ", "), ".",
      call. = FALSE
    )
  }
  snp_contrast
}

make_snp_fixed_effect_mask <- function(Xfix, mean_fun, snp_effect_parameters = NULL) {
  mean_fun <- validate_mean_fun(mean_fun)
  Xfix <- as.matrix(Xfix)
  parameters <- resolve_snp_effect_parameters(mean_fun, snp_effect_parameters)
  mask <- validate_fixed_effect_mask(NULL, Xfix, mean_fun)
  snp_row <- match("SNP", colnames(Xfix))
  if (is.na(snp_row)) {
    stop("Xfix must contain a column named 'SNP' for an SNP-effect scan.", call. = FALSE)
  }
  mask[snp_row, ] <- colnames(mask) %in% parameters
  mask
}

is_snp_fixed_effect_estimable <- function(Xfix, tolerance = 1e-7) {
  Xfix <- as.matrix(Xfix)
  snp_column <- match("SNP", colnames(Xfix))
  if (is.na(snp_column)) return(FALSE)
  snp <- as.numeric(Xfix[, snp_column])
  if (!length(snp) || any(!is.finite(snp))) return(FALSE)
  scale <- max(1, max(abs(snp)))
  if (diff(range(snp)) <= tolerance * scale) return(FALSE)

  nuisance <- Xfix[, -snp_column, drop = FALSE]
  nuisance_rank <- if (ncol(nuisance)) qr(nuisance, tol = tolerance)$rank else 0L
  augmented_rank <- qr(cbind(nuisance, SNP = snp), tol = tolerance)$rank
  identical(as.integer(augmented_rank), as.integer(nuisance_rank + 1L))
}

expand_fixed_effect_coefficients <- function(b_hat, fixed_effect_mask, Xfix, mean_fun) {
  mean_fun <- validate_mean_fun(mean_fun)
  mask <- validate_fixed_effect_mask(fixed_effect_mask, Xfix, mean_fun)
  active <- as.vector(mask)
  if (length(b_hat) != sum(active)) {
    stop(
      "Length of b_hat (", length(b_hat),
      ") does not equal the number of active fixed-effect coefficients (",
      sum(active), ").",
      call. = FALSE
    )
  }
  out <- numeric(length(active))
  out[active] <- as.numeric(b_hat)
  out
}

build_Xstar <- function(J_list, Xfix, fixed_effect_mask = NULL, mean_fun = NULL) {
  n <- nrow(Xfix)
  Xstar_list <- vector("list", n)
  for (i in seq_len(n)) {
    xi <- matrix(Xfix[i, ], nrow = 1)
    Xstar_list[[i]] <- kronecker(J_list[[i]], xi)
  }
  Xstar <- as.matrix(do.call(rbind, Xstar_list))
  if (is.null(fixed_effect_mask)) return(Xstar)
  if (is.null(mean_fun)) {
    stop("mean_fun is required when fixed_effect_mask is supplied.", call. = FALSE)
  }
  mask <- validate_fixed_effect_mask(fixed_effect_mask, Xfix, mean_fun)
  active <- as.vector(mask)
  if (all(active)) return(Xstar)
  Xstar[, active, drop = FALSE]
}

build_Zstar <- function(J_list) {
  Matrix::bdiag(J_list)
}

build_ytil <- function(pheno, time, theta_mat, J_list, mean_fun = mean_logistic()) {
  mean_fun <- validate_mean_fun(mean_fun)
  n_time <- nrow(pheno)
  n <- ncol(pheno)
  ytil <- numeric(n * n_time)

  for (i in seq_len(n)) {
    idx <- ((i - 1) * n_time + 1):(i * n_time)
    mu <- mean_fun$mu(theta_mat[i, ], time)
    ytil[idx] <- pheno[, i] - mu + as.numeric(J_list[[i]] %*% theta_mat[i, ])
  }
  ytil
}

build_linearized_mats <- function(pheno, time, theta_mat, Xfix,
                                  mean_fun = mean_logistic(),
                                  fixed_effect_mask = NULL, optimized = FALSE) {
  mean_fun <- validate_mean_fun(mean_fun)
  mask <- validate_fixed_effect_mask(fixed_effect_mask, Xfix, mean_fun)
  if (isTRUE(optimized) && identical(mean_fun$builtin_id, "logistic")) {
    lin <- tryCatch(logistic_linearization_cpp(
      as.matrix(pheno), as.numeric(time), as.matrix(theta_mat), as.matrix(Xfix), mask
    ), error = function(e) NULL)
    if (!is.null(lin)) {
      lin$ytil <- as.numeric(lin$ytil)
      return(lin)
    }
  }
  full_mask <- all(mask)
  if (full_mask && identical(mean_fun$builtin_id, "gompertz") &&
      exists("build_linearized_mats_cpp", mode = "function")) {
    out <- tryCatch(
      build_linearized_mats_cpp(
        pheno = as.matrix(pheno),
        time = as.numeric(time),
        theta = as.matrix(theta_mat),
        Xfix = as.matrix(Xfix)
      ),
      error = function(e) NULL
    )
    if (!is.null(out)) return(out)
  }

  n <- ncol(pheno)
  J_list <- lapply(seq_len(n), function(i) mean_fun$jac(theta_mat[i, ], time))
  list(
    Xstar = build_Xstar(
      J_list, Xfix,
      fixed_effect_mask = mask,
      mean_fun = mean_fun
    ),
    Zstar = build_Zstar(J_list),
    ytil = build_ytil(pheno, time, theta_mat, J_list, mean_fun = mean_fun)
  )
}

joint_sad_kinds <- function() {
  c(
    "sad1_shared_phi_separate_gamma",
    "sad1_shared_phi_separate_gamma_correlated"
  )
}

random_cov_kinds <- function() {
  c("diagonal", "paired_environment", "paired_environment_shared", "unstructured")
}

random_cov_n_rho <- function(random_cov = NULL) {
  kind <- random_cov$kind %||% "diagonal"
  if (identical(kind, "diagonal")) return(0L)
  if (!kind %in% random_cov_kinds()) {
    stop("Unsupported random-effect covariance kind: ", kind, call. = FALSE)
  }
  if (identical(kind, "unstructured")) {
    p <- full_genetic_spec(random_cov$npar)$npar
    return(as.integer(p * (p - 1L) / 2L))
  }
  if (identical(kind, "paired_environment_shared")) return(1L)
  pairs <- as.matrix(
    random_cov$pairs %||% cbind(seq_len(3L), 3L + seq_len(3L))
  )
  as.integer(nrow(pairs))
}

make_random_param_cov <- function(tau2, random_cov = NULL, random_rho = NULL) {
  tau2 <- as.numeric(tau2)
  if (!length(tau2) || any(!is.finite(tau2)) || any(tau2 <= 0)) {
    stop("tau2 must be finite and positive.", call. = FALSE)
  }
  G <- diag(tau2, nrow = length(tau2))
  kind <- random_cov$kind %||% "diagonal"
  if (identical(kind, "diagonal")) return(G)
  if (identical(kind, "unstructured"))
    return(full_genetic_matrix(tau2, random_cov, random_rho))
  if (!kind %in% c("paired_environment", "paired_environment_shared")) {
    stop("Unsupported random-effect covariance kind: ", kind, call. = FALSE)
  }
  pairs <- as.matrix(random_cov$pairs %||% cbind(seq_len(3L), 3L + seq_len(3L)))
  storage.mode(pairs) <- "integer"
  if (ncol(pairs) != 2L || any(!is.finite(pairs)) ||
      any(pairs < 1L) || any(pairs > length(tau2)) ||
      anyDuplicated(as.vector(pairs))) {
    stop("random_cov$pairs must contain disjoint valid parameter pairs.", call. = FALSE)
  }
  rho_input <- as.numeric(random_rho %||% 0)
  if (identical(kind, "paired_environment_shared")) {
    rho <- rep(rho_input[1], nrow(pairs))
  } else {
    rho <- rep(rho_input, length.out = nrow(pairs))
  }
  rho_upper <- as.numeric(random_cov$rho_upper %||% 0.95)[1]
  if (!is.finite(rho_upper) || rho_upper <= 0 || rho_upper >= 1 ||
      any(!is.finite(rho)) || any(abs(rho) >= 1)) {
    stop("Random-effect correlations must be finite and strictly inside (-1, 1).",
         call. = FALSE)
  }
  rho <- pmin(pmax(rho, -rho_upper), rho_upper)
  for (j in seq_len(nrow(pairs))) {
    a <- pairs[j, 1]
    b <- pairs[j, 2]
    G[a, b] <- G[b, a] <- rho[j] * sqrt(tau2[a] * tau2[b])
  }
  if (any(eigen(G, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
    stop("The parameter-level random-effect covariance is not positive definite.",
         call. = FALSE)
  }
  G
}

build_V <- function(Zstar, K, tau2, Sigma, random_cov = NULL,
                    random_rho = NULL) {
  G <- make_random_param_cov(tau2, random_cov, random_rho)
  Kg <- kronecker(K, G)
  Zmat <- as.matrix(Zstar)
  V1 <- as.matrix(Zmat %*% Kg %*% t(Zmat))
  V2 <- kronecker(Matrix::Diagonal(nrow(K), 1), Sigma)
  V1 + as.matrix(V2)
}

make_resid_sigma <- function(phi, gamma, n_time, resid_cov = NULL,
                             resid_rho = NULL) {
  kind <- resid_cov$kind %||% "sad1"
  if (is_extended_residual(resid_cov)) {
    if (length(resid_cov$time) != n_time || is.null(resid_rho)) {
      stop("The residual model requires aligned times and parameters.", call. = FALSE)
    }
    fixed <- resid_cov$.p3d
    if (!is.null(fixed) && identical(fixed$par, resid_rho)) return(fixed$Sigma)
    return(residual_matrix(resid_cov, resid_rho))
  }
  if (kind %in% joint_sad_kinds()) {
    n_time_env <- as.integer(resid_cov$n_time_env %||% (n_time %/% 2L))
    if (n_time_env < 1L || 2L * n_time_env != n_time) {
      stop("Joint SAD covariance requires n_time = 2 * n_time_env.", call. = FALSE)
    }
    phi_upper <- resid_cov$phi_upper %||% 0.999
    phi <- min(max(phi[1], 1e-4), phi_upper)
    gamma <- rep(gamma, length.out = 2L)
    S <- sad1_base(phi, n_time_env, phi_upper = phi_upper)
    if (identical(kind, "sad1_shared_phi_separate_gamma_correlated")) {
      rho_upper <- as.numeric(resid_cov$rho_upper %||% 0.95)[1]
      rho <- as.numeric(resid_rho %||% 0)[1]
      if (!is.finite(rho_upper) || rho_upper <= 0 || rho_upper >= 1 ||
          !is.finite(rho) || abs(rho) >= 1) {
        stop("The cross-environment residual correlation must be inside (-1, 1).",
             call. = FALSE)
      }
      rho <- min(max(rho, -rho_upper), rho_upper)
      cross <- rho * gamma[1] * gamma[2] * S
      return(rbind(
        cbind((gamma[1]^2) * S, cross),
        cbind(cross, (gamma[2]^2) * S)
      ))
    }
    return(as.matrix(Matrix::bdiag((gamma[1]^2) * S, (gamma[2]^2) * S)))
  }
  if (kind == "sad1_sum") {
    phi <- rep(phi, length.out = 2L)
    gamma <- rep(gamma, length.out = 2L)
    return((gamma[1]^2) * sad1_base(phi[1], n_time) + (gamma[2]^2) * sad1_base(phi[2], n_time))
  }
  if (kind == "sad1_shared_sum") {
    phi <- phi[1]
    gamma <- gamma[1]
    return(2 * (gamma^2) * sad1_base(phi, n_time))
  }
  if (!identical(kind, "sad1")) {
    stop("Unsupported residual covariance kind: ", kind, call. = FALSE)
  }
  (gamma[1]^2) * sad1_base(phi[1], n_time)
}

parse_var_vec <- function(var_vec, p, resid_cov = NULL, random_cov = NULL) {
  kind <- resid_cov$kind %||% "sad1"
  resid_rho <- NULL
  if (is_extended_residual(resid_cov)) {
    phi <- gamma <- NA_real_
    nr <- length(resid_cov$start)
    resid_rho <- pmin(resid_cov$upper, pmax(resid_cov$lower, var_vec[seq_len(nr)]))
    tau_start <- nr + 1L
  } else if (kind == "sad1_sum") {
    phi <- c(stats::plogis(var_vec[1]), stats::plogis(var_vec[3]))
    phi <- pmin(pmax(phi, 1e-4), 0.98)
    gamma <- exp(c(var_vec[2], var_vec[4]))
    tau_start <- 5L
  } else if (kind %in% joint_sad_kinds()) {
    phi_upper <- resid_cov$phi_upper %||% 0.999
    fixed_phi <- resid_cov$fixed_phi %||% NULL
    if (!is.null(fixed_phi)) {
      fixed_phi <- as.numeric(fixed_phi)[1]
      if (!is.finite(fixed_phi) || fixed_phi <= 0 || fixed_phi > phi_upper) {
        stop("resid_cov$fixed_phi must be positive and no greater than phi_upper.", call. = FALSE)
      }
      phi <- fixed_phi
      gamma <- exp(var_vec[1:2])
      tau_start <- 3L
    } else {
      phi <- min(max(stats::plogis(var_vec[1]), 1e-4), phi_upper)
      gamma <- exp(var_vec[2:3])
      tau_start <- 4L
    }
  } else {
    phi <- min(max(stats::plogis(var_vec[1]), 1e-4), 0.98)
    gamma <- exp(var_vec[2])
    tau_start <- 3L
  }
  tau2 <- exp(var_vec[seq.int(tau_start, tau_start + p - 1L)])
  next_index <- tau_start + p
  if (identical(kind, "sad1_shared_phi_separate_gamma_correlated")) {
    resid_rho <- tanh(var_vec[next_index])
    next_index <- next_index + 1L
  }
  random_rho <- NULL
  if ((random_cov$kind %||% "diagonal") %in%
      c("paired_environment", "paired_environment_shared", "unstructured")) {
    n_rho <- random_cov_n_rho(random_cov)
    random_rho <- tanh(var_vec[seq.int(next_index, next_index + n_rho - 1L)])
    next_index <- next_index + n_rho
  }
  list(
    phi = phi, gamma = gamma, tau2 = tau2, tau_start = tau_start,
    resid_rho = resid_rho, random_rho = random_rho,
    Gpar = make_random_param_cov(tau2, random_cov, random_rho),
    next_index = next_index
  )
}

resolve_reml_engine <- function(reml_engine = NULL, solver = "henderson") {
  if (is.null(reml_engine)) {
    return(if (identical(solver, "henderson")) "henderson" else "dense")
  }
  match.arg(reml_engine, c("henderson", "dense"))
}

prepare_henderson_kinship <- function(K) {
  K <- as.matrix(K)
  tryCatch({
    cholK <- chol(K)
    list(
      ok = TRUE,
      Kinv = chol2inv(cholK),
      logdetK = 2 * sum(log(diag(cholK))),
      error_message = NULL
    )
  }, error = function(e) {
    list(ok = FALSE, Kinv = NULL, logdetK = NA_real_, error_message = conditionMessage(e))
  })
}

reml_nll_dense <- function(var_vec, ytil, Xstar, Zstar, K, n, n_time, p,
                           resid_cov = NULL, random_cov = NULL) {
  kind <- resid_cov$kind %||% "sad1"
  if (kind == "sad1" &&
      identical(random_cov$kind %||% "diagonal", "diagonal") &&
      exists("reml_nll_dense_cpp", mode = "function")) {
    val_cpp <- tryCatch(
      reml_nll_dense_cpp(
        var_vec = var_vec,
        y = as.numeric(ytil),
        X = as.matrix(Xstar),
        Z = Zstar,
        K = as.matrix(K),
        n_time = as.integer(n_time),
        p = as.integer(p)
      ),
      error = function(e) NA_real_
    )
    if (is.finite(val_cpp)) return(val_cpp)
  }

  Xstar <- as.matrix(Xstar)
  parsed <- parse_var_vec(
    var_vec, p = p, resid_cov = resid_cov, random_cov = random_cov
  )
  phi <- parsed$phi
  gamma <- parsed$gamma
  tau2 <- parsed$tau2
  Sigma <- make_resid_sigma(
    phi, gamma, n_time, resid_cov = resid_cov, resid_rho = parsed$resid_rho
  )

  val <- tryCatch({
    V <- build_V(
      Zstar, K, tau2, Sigma,
      random_cov = random_cov, random_rho = parsed$random_rho
    )
    V <- V + diag(1e-8, nrow(V))
    cholV <- chol(V)

    VinvX <- backsolve(cholV, forwardsolve(t(cholV), Xstar))
    Vinvy <- backsolve(cholV, forwardsolve(t(cholV), ytil))

    XtVinvX <- crossprod(Xstar, VinvX)
    XtVinvX <- XtVinvX + diag(1e-10, nrow(XtVinvX))
    cholXt <- chol(XtVinvX)

    beta_hat <- backsolve(cholXt, forwardsolve(t(cholXt), crossprod(Xstar, Vinvy)))
    Py <- Vinvy - VinvX %*% beta_hat

    0.5 * (
      2 * sum(log(diag(cholV))) +
        2 * sum(log(diag(cholXt))) +
        sum(ytil * Py)
    )
  }, error = function(e) {
    1e30
  })

  if (!is.finite(val)) 1e30 else val
}

reml_nll <- function(var_vec,
                     ytil,
                     Xstar,
                     Zstar,
                     K,
                     n,
                     n_time,
                     p,
                     resid_cov = NULL,
                     random_cov = NULL,
                     reml_engine = "dense",
                     henderson_context = NULL) {
  reml_engine <- match.arg(reml_engine, c("henderson", "dense"))
  if (identical(reml_engine, "dense")) {
    return(reml_nll_dense(
      var_vec, ytil, Xstar, Zstar, K, n, n_time, p,
      resid_cov = resid_cov, random_cov = random_cov
    ))
  }

  if (is.null(henderson_context) || !isTRUE(henderson_context$ok) ||
      !exists("reml_nll_henderson_cpp", mode = "function")) {
    return(1e30)
  }
  parsed <- parse_var_vec(
    var_vec, p = p, resid_cov = resid_cov, random_cov = random_cov
  )
  Sigma <- make_resid_sigma(
    parsed$phi, parsed$gamma, n_time, resid_cov = resid_cov,
    resid_rho = parsed$resid_rho
  )
  generalized <- !identical(random_cov$kind %||% "diagonal", "diagonal")
  if (isTRUE(henderson_context$blocks)) {
    block_G <- if (p == 1L && !generalized) matrix(parsed$tau2, 1L, 1L) else parsed$Gpar
    fast <- tryCatch(reml_henderson_block_cpp(
      as.numeric(ytil), as.matrix(Xstar), Zstar, henderson_context$Kinv,
      henderson_context$logdetK, block_G, Sigma
    ), error = function(e) NA_real_)
    if (is.finite(fast) && fast < 1e29) return(fast)
  }
  val <- tryCatch(
    if (generalized) reml_nll_henderson_gpar_cpp(
      y = as.numeric(ytil),
      X = as.matrix(Xstar),
      Z = Zstar,
      Kinv = henderson_context$Kinv,
      logdetK = henderson_context$logdetK,
      Gpar = as.matrix(parsed$Gpar),
      Sigma = as.matrix(Sigma),
      residual_jitter = 1e-8,
      fixed_jitter = 1e-10
    ) else reml_nll_henderson_cpp(
      y = as.numeric(ytil),
      X = as.matrix(Xstar),
      Z = Zstar,
      Kinv = henderson_context$Kinv,
      logdetK = henderson_context$logdetK,
      tau2 = as.numeric(parsed$tau2),
      Sigma = as.matrix(Sigma),
      residual_jitter = 1e-8,
      fixed_jitter = 1e-10
    ),
    error = function(e) 1e30
  )
  if (!is.finite(val)) 1e30 else val
}

solve_lmm_R_dense <- function(ytil, Xstar, Zstar, K, phi, gamma, tau2, n_time,
                              resid_cov = NULL, resid_rho = NULL,
                              random_cov = NULL, random_rho = NULL) {
  tryCatch({
    Xstar <- as.matrix(Xstar)
    p <- length(tau2)
    Sigma <- make_resid_sigma(
      phi, gamma, n_time, resid_cov = resid_cov, resid_rho = resid_rho
    )
    V <- build_V(
      Zstar, K, tau2, Sigma,
      random_cov = random_cov, random_rho = random_rho
    )
    V <- V + diag(1e-8, nrow(V))
    cholV <- chol(V)

    VinvX <- backsolve(cholV, forwardsolve(t(cholV), Xstar))
    Vinvy <- backsolve(cholV, forwardsolve(t(cholV), ytil))

    XtVinvX <- crossprod(Xstar, VinvX)
    XtVinvX <- XtVinvX + diag(1e-10, nrow(XtVinvX))
    cholXt <- chol(XtVinvX)
    b_hat <- backsolve(cholXt, forwardsolve(t(cholXt), crossprod(Xstar, Vinvy)))

    G <- make_random_param_cov(tau2, random_cov, random_rho)
    Kg <- kronecker(K, G)
    resid <- as.numeric(ytil - Xstar %*% b_hat)
    Vinv_resid <- backsolve(cholV, forwardsolve(t(cholV), resid))
    Zmat <- as.matrix(Zstar)
    u_hat <- as.numeric(Kg %*% (t(Zmat) %*% Vinv_resid))

    logdetV <- 2 * sum(log(diag(cholV)))
    profile_quad <- as.numeric(crossprod(ytil, Vinvy) - crossprod(b_hat, crossprod(Xstar, Vinvy)))
    ml_nll <- 0.5 * (logdetV + profile_quad)

    list(
      b_hat = b_hat, u_hat = u_hat, V = V, XtVinvX = XtVinvX,
      ml_nll = ml_nll, ok = TRUE
    )
  }, error = function(e) {
    list(ok = FALSE, error_message = conditionMessage(e))
  })
}

solve_lmm <- function(ytil,
                      Xstar,
                      Zstar,
                      K,
                      phi,
                      gamma,
                      tau2,
                      n_time,
                      solver = c("henderson", "cpp_dense", "R_dense"),
                      fallback = TRUE,
                      resid_cov = NULL,
                      resid_rho = NULL,
                      random_cov = NULL,
                      random_rho = NULL,
                      cache = NULL, fixed_variance = FALSE) {
  solver <- match.arg(solver)
  Xstar_mat <- as.matrix(Xstar)
  ytil_vec <- as.numeric(ytil)
  can_use_cpp <- (is.null(resid_cov) ||
    identical(resid_cov$kind %||% "sad1", "sad1")) &&
    identical(random_cov$kind %||% "diagonal", "diagonal")

  if (solver == "henderson" && needs_genetic_factor(random_cov, random_rho)) {
    L <- full_genetic_factor(tau2, random_cov, random_rho)
    p <- length(tau2)
    ZL <- Zstar %*% kronecker(Matrix::Diagonal(nrow(K)), Matrix::Matrix(L, sparse = TRUE))
    ans <- solve_lmm(ytil_vec, Xstar_mat, ZL, K, phi, gamma, rep(1, p), n_time,
                     solver, fallback, resid_cov, resid_rho, cache = cache,
                     fixed_variance = fixed_variance)
    if (isTRUE(ans$ok)) {
      u <- L %*% matrix(ans$u_hat, nrow = p)
      ans$u_hat[] <- as.numeric(u)
    }
    return(ans)
  }
  if (solver == "henderson" && exists("solve_lmm_henderson_sigma_cpp", mode = "function")) {
    if (!is.null(cache)) {
      fast <- tryCatch(cached_henderson(
        cache, ytil_vec, Xstar_mat, Zstar, K, phi, gamma, tau2, n_time,
        resid_cov, resid_rho, random_cov, random_rho, fixed_variance
      ), error = function(e) NULL)
      if (!is.null(fast)) return(fast)
    }
    Sigma <- make_resid_sigma(
      phi, gamma, n_time, resid_cov = resid_cov, resid_rho = resid_rho
    )
    generalized <- !identical(random_cov$kind %||% "diagonal", "diagonal")
    out <- tryCatch(
      if (generalized) solve_lmm_henderson_gpar_sigma_cpp(
        y = ytil_vec,
        X = Xstar_mat,
        Z = Zstar,
        K = as.matrix(K),
        Gpar = make_random_param_cov(tau2, random_cov, random_rho),
        Sigma = as.matrix(Sigma),
        residual_jitter = 1e-8,
        fixed_jitter = 1e-10
      ) else solve_lmm_henderson_sigma_cpp(
        y = ytil_vec,
        X = Xstar_mat,
        Z = Zstar,
        K = as.matrix(K),
        tau2 = as.numeric(tau2),
        Sigma = as.matrix(Sigma),
        residual_jitter = 1e-8,
        fixed_jitter = 1e-10
      ),
      error = function(e) list(ok = FALSE, error_message = conditionMessage(e))
    )
    if (isTRUE(out$ok)) {
      out$solver <- "henderson"
      return(out)
    }
    if (!isTRUE(fallback)) return(out)
  }

  if (can_use_cpp && solver %in% c("henderson", "cpp_dense") && exists("solve_lmm_dense_cpp", mode = "function")) {
    out <- tryCatch(
      solve_lmm_dense_cpp(
        y = ytil_vec,
        X = Xstar_mat,
        Z = Zstar,
        K = as.matrix(K),
        phi = phi,
        gamma = gamma,
        tau2 = as.numeric(tau2),
        n_time = as.integer(n_time)
      ),
      error = function(e) list(ok = FALSE, error_message = conditionMessage(e))
    )
    if (isTRUE(out$ok)) {
      out$solver <- "cpp_dense"
      return(out)
    }
    if (!isTRUE(fallback) || solver == "cpp_dense") return(out)
  }

  out <- solve_lmm_R_dense(
    ytil_vec, Xstar_mat, Zstar, K, phi, gamma, tau2, n_time,
    resid_cov = resid_cov, resid_rho = resid_rho,
    random_cov = random_cov, random_rho = random_rho
  )
  out$solver <- "R_dense"
  out
}

vec_to_B <- function(b_vec, c, p) {
  matrix(b_vec, nrow = c, ncol = p, byrow = FALSE)
}

update_theta <- function(Xfix, b_hat, u_hat, n, c, p,
                         fixed_effect_mask = NULL,
                         mean_fun = NULL) {
  if (is.null(fixed_effect_mask)) {
    B <- vec_to_B(b_hat, c = c, p = p)
  } else {
    if (is.null(mean_fun)) {
      stop("mean_fun is required when fixed_effect_mask is supplied.", call. = FALSE)
    }
    b_full <- expand_fixed_effect_coefficients(
      b_hat, fixed_effect_mask, Xfix, mean_fun
    )
    B <- vec_to_B(b_full, c = c, p = p)
  }
  theta_fix <- Xfix %*% B
  theta_u <- matrix(u_hat, nrow = n, ncol = p, byrow = TRUE)
  theta_fix + theta_u
}

clip_gompertz <- function(theta_mat, time) {
  tmin <- min(time)
  tmax <- max(time)
  trng <- diff(range(time))
  if (!is.finite(trng) || trng <= 0) trng <- 1

  theta_mat[, 1] <- pmax(theta_mat[, 1], 1e-4)
  theta_mat[, 2] <- pmax(theta_mat[, 2], 1e-4)
  theta_mat[, 3] <- pmin(pmax(theta_mat[, 3], tmin - 2 * trng), tmax + 2 * trng)
  theta_mat
}

make_Xfix <- function(snp_vec = NULL, Q = NULL, n = NULL, include_intercept = TRUE) {
  if (!is.null(Q)) {
    n <- nrow(Q)
  } else if (!is.null(snp_vec)) {
    n <- length(snp_vec)
  } else if (is.null(n) || !is.finite(n) || n <= 0) {
    stop("n is required when both Q and snp_vec are NULL.", call. = FALSE)
  }

  Qm <- if (!is.null(Q)) as.matrix(Q) else NULL
  if (!is.null(Qm) && is.null(colnames(Qm))) {
    colnames(Qm) <- paste0("Q", seq_len(ncol(Qm)))
  }

  intercept <- rep(1, n)
  snp_col <- if (!is.null(snp_vec)) {
    matrix(snp_vec, ncol = 1, dimnames = list(NULL, "SNP"))
  } else {
    NULL
  }

  if (is.null(snp_vec)) {
    if (is.null(Qm)) {
      if (!include_intercept) stop("At least one fixed effect is required.", call. = FALSE)
      X <- matrix(intercept, ncol = 1)
      colnames(X) <- "Intercept"
      return(X)
    }
    if (include_intercept) return(cbind(Intercept = intercept, Qm))
    return(Qm)
  }

  if (is.null(Qm)) {
    if (include_intercept) return(cbind(Intercept = intercept, snp_col))
    return(snp_col)
  }
  if (include_intercept) return(cbind(Intercept = intercept, snp_col, Qm))
  cbind(snp_col, Qm)
}

fit_curve_param_LMM <- function(pheno,
                                t,
                                Xfix,
                                K,
                                max_outer = 30,
                                max_reml_optim = 100,
                                tol_theta = 1e-1,
                                var_init = list(phi = 0.8, gamma = 0.1, tau2 = c(0.2, 0.2, 0.2)),
                                theta_init = NULL,
                                fix_var = FALSE,
                                verbose = TRUE,
                                damp_alpha = 0.2,
                                fix_tau3 = FALSE,
                                reml_every = 1L,
                                reml_stop_after = Inf,
                                solver = c("henderson", "cpp_dense", "R_dense"),
                                reml_engine = NULL,
                                mean_fun = mean_logistic(),
                                resid_cov = NULL,
                                random_cov = NULL,
                                fixed_effect_mask = NULL,
                                tol_ml = Inf,
                                relative_theta = FALSE,
                                convergence_metric = c("theta_max", "profile_fixed_effects"),
                                theta_quantile = 0.99,
                                theta_max_multiplier = 10,
                                tol_curve = NULL,
                                tau2_lower = 1e-6,
                                tau2_upper = 50,
                                optimization = c("auto", "legacy"),
                                cache = NULL, first_step = NULL, scan_only = FALSE,
                                .null_request = FALSE) {
  optimization <- match.arg(optimization)
  solver <- match.arg(solver)
  convergence_metric <- match.arg(convergence_metric)
  solver_requested <- solver
  reml_engine_requested <- resolve_reml_engine(reml_engine, solver = solver)
  mean_fun <- validate_mean_fun(mean_fun)
  pheno <- as.matrix(pheno)
  n_time <- nrow(pheno)
  n <- ncol(pheno)
  c_dim <- ncol(Xfix)
  p <- mean_fun$npar

  if (length(t) != n_time) stop("length(t) must equal nrow(pheno).", call. = FALSE)
  if (nrow(Xfix) != n) stop("nrow(Xfix) must equal ncol(pheno).", call. = FALSE)
  if (nrow(K) != n || ncol(K) != n) stop("K must be n x n.", call. = FALSE)
  fixed_effect_mask <- validate_fixed_effect_mask(
    fixed_effect_mask, Xfix, mean_fun
  )
  n_fixed <- sum(fixed_effect_mask)

  optimized <- optimization == "auto" && solver == "henderson"
  if (!optimized) cache <- first_step <- NULL
  if (optimized && is.null(cache)) cache <- new_solver_cache()
  K <- cache$K %||% stabilize_kinship(K)
  henderson_context <- NULL
  reml_engine_used <- reml_engine_requested
  reml_fallback <- FALSE
  reml_fallback_reason <- NULL
  if (identical(reml_engine_used, "henderson")) {
    henderson_context <- cache$reml %||% prepare_henderson_kinship(K)
    if (optimized) {
      henderson_context$blocks <- TRUE
      cache$reml <- henderson_context
    }
    if (!isTRUE(henderson_context$ok)) {
      reml_engine_used <- "dense"
      reml_fallback <- TRUE
      reml_fallback_reason <- paste0(
        "Henderson K factorization failed: ", henderson_context$error_message
      )
      solver <- if (identical(resid_cov$kind %||% "sad1", "sad1")) "cpp_dense" else "R_dense"
    }
  }

  if (is.null(theta_init)) {
    th0 <- mean_fun$init(pheno, t)
    theta_mat <- matrix(rep(th0, n), nrow = n, ncol = p, byrow = TRUE)
  } else {
    theta_mat <- theta_init
    if (!all(dim(theta_mat) == c(n, p))) {
      stop("theta_init must be n x ", p, ".", call. = FALSE)
    }
  }
  colnames(theta_mat) <- mean_fun$par_names
  theta_mat <- mean_fun$clip(theta_mat, t)

  extended <- is_extended_residual(resid_cov)
  phi0 <- var_init$phi %||% var_init$phi1 %||% 0.8
  gamma0 <- var_init$gamma %||% var_init$gamma1 %||% 0.1
  phi_upper <- if ((resid_cov$kind %||% "sad1") %in% joint_sad_kinds()) {
    resid_cov$phi_upper %||% 0.999
  } else 0.98
  fixed_phi <- if ((resid_cov$kind %||% "sad1") %in% joint_sad_kinds()) {
    resid_cov$fixed_phi %||% NULL
  } else NULL
  phi <- if (is.null(fixed_phi)) {
    min(max(phi0[1], 1e-4), phi_upper)
  } else {
    fixed_phi <- as.numeric(fixed_phi)[1]
    if (!is.finite(fixed_phi) || fixed_phi <= 0 || fixed_phi > phi_upper) {
      stop("resid_cov$fixed_phi must be positive and no greater than phi_upper.", call. = FALSE)
    }
    fixed_phi
  }
  gamma <- min(max(gamma0[1], 1e-4), 10)
  resid_kind <- resid_cov$kind %||% "sad1"
  if (resid_kind == "sad1_sum") {
    phi <- c(
      var_init$phi1 %||% phi,
      var_init$phi2 %||% phi
    )
    phi <- pmin(pmax(phi, 1e-4), 0.98)
    gamma <- c(
      var_init$gamma1 %||% gamma,
      var_init$gamma2 %||% gamma
    )
    gamma <- pmin(pmax(gamma, 1e-4), 10)
  } else if (resid_kind %in% joint_sad_kinds()) {
    phi <- if (is.null(fixed_phi)) {
      min(max((var_init$phi %||% phi)[1], 1e-4), phi_upper)
    } else fixed_phi
    gamma <- var_init$gamma %||% c(
      var_init$gamma1 %||% gamma[1],
      var_init$gamma2 %||% gamma[1]
    )
    gamma <- pmin(pmax(rep(gamma, length.out = 2L), 1e-4), 10)
  }
  resid_rho <- NULL
  if (extended) {
    if (!identical(as.numeric(resid_cov$time), as.numeric(t))) {
      stop("Residual covariance times do not match the fitted curve.", call. = FALSE)
    }
    phi <- gamma <- NA_real_
    resid_rho <- var_init$resid_par %||% resid_cov$start
    if (!is.numeric(resid_rho) || length(resid_rho) != length(resid_cov$start) ||
        any(!is.finite(resid_rho)) || any(resid_rho < resid_cov$lower) ||
        any(resid_rho > resid_cov$upper)) {
      stop("Invalid residual parameter vector in var_init$resid_par.", call. = FALSE)
    }
    names(resid_rho) <- names(resid_cov$start)
    make_resid_sigma(phi, gamma, n_time, resid_cov, resid_rho)
  } else if (identical(resid_kind, "sad1_shared_phi_separate_gamma_correlated")) {
    resid_rho_upper <- as.numeric(resid_cov$rho_upper %||% 0.95)[1]
    if (!is.finite(resid_rho_upper) || resid_rho_upper <= 0 ||
        resid_rho_upper >= 1) {
      stop("resid_cov$rho_upper must be in (0, 1).", call. = FALSE)
    }
    resid_rho <- min(max(as.numeric(var_init$resid_rho %||% 0)[1],
                         -resid_rho_upper), resid_rho_upper)
  }
  random_kind <- random_cov$kind %||% "diagonal"
  random_rho <- NULL
  if (random_kind %in% c("paired_environment", "paired_environment_shared", "unstructured")) {
    if (random_kind == "unstructured") {
      if (!isTRUE(random_cov$npar == p)) stop("Wrong genetic covariance dimension.", call. = FALSE)
      if (length(var_init$random_rho)) {
        full_genetic_matrix(rep(1, p), random_cov, var_init$random_rho)
        if (any(abs(var_init$random_rho) > random_cov$rho_upper + 1e-12))
          stop("Initial partial correlations exceed the model bound.", call. = FALSE)
      } else var_init$random_rho <- NULL
    }
    n_random_rho <- random_cov_n_rho(random_cov)
    random_rho_upper <- as.numeric(random_cov$rho_upper %||% 0.95)[1]
    if (!is.finite(random_rho_upper) || random_rho_upper <= 0 ||
        random_rho_upper >= 1) {
      stop("random_cov$rho_upper must be in (0, 1).", call. = FALSE)
    }
    random_rho <- rep(as.numeric(var_init$random_rho %||% 0),
                      length.out = n_random_rho)
    random_rho <- pmin(pmax(random_rho, -random_rho_upper), random_rho_upper)
  } else if (!identical(random_kind, "diagonal")) {
    stop("Unsupported random-effect covariance kind: ", random_kind,
         call. = FALSE)
  }
  if (is.null(var_init$tau2)) var_init$tau2 <- rep(0.2, p)
  var_init$tau2 <- rep(as.numeric(var_init$tau2), length.out = p)
  tau2_lower <- rep(as.numeric(tau2_lower), length.out = p)
  tau2_upper <- rep(as.numeric(tau2_upper), length.out = p)
  if (any(!is.finite(tau2_lower)) || any(!is.finite(tau2_upper)) ||
      any(tau2_lower <= 0) || any(tau2_upper <= tau2_lower)) {
    stop("tau2 bounds must be finite, positive, and ordered.", call. = FALSE)
  }
  tau2 <- pmin(pmax(var_init$tau2, tau2_lower), tau2_upper)
  if (fix_tau3 && p >= 3) tau2[3] <- 1e-6

  last_theta <- theta_mat
  sol <- NULL
  converged <- FALSE
  n_iter <- 0L
  previous_ml_nll <- NA_real_
  previous_b_hat <- NULL
  ml_change <- Inf
  fixed_effect_change <- Inf
  theta_change_quantile <- Inf
  theta_change_rms <- Inf
  curve_change_max <- Inf
  curve_change_quantile <- Inf
  if (is.null(tol_curve)) tol_curve <- tol_theta
  theta_quantile <- as.numeric(theta_quantile)[1]
  theta_max_multiplier <- as.numeric(theta_max_multiplier)[1]
  if (!is.finite(theta_quantile) || theta_quantile <= 0 || theta_quantile > 1) {
    stop("theta_quantile must be in (0, 1].", call. = FALSE)
  }
  if (!is.finite(theta_max_multiplier) || theta_max_multiplier < 1) {
    stop("theta_max_multiplier must be at least 1.", call. = FALSE)
  }
  if (!is.finite(tol_curve) || tol_curve <= 0) {
    stop("tol_curve must be positive and finite.", call. = FALSE)
  }
  phenotype_range <- diff(range(pheno, finite = TRUE))
  if (!is.finite(phenotype_range) || phenotype_range <= 0) phenotype_range <- 1
  timing <- c(
    linearize_sec = 0,
    reml_sec = 0,
    reml_henderson_sec = 0,
    reml_dense_sec = 0,
    solve_sec = 0,
    theta_sec = 0
  )

  reml_every <- as.integer(reml_every)
  if (!is.finite(reml_every) || reml_every < 1L) reml_every <- 1L
  if (is.null(reml_stop_after)) reml_stop_after <- Inf
  reml_status <- NULL

  kind <- mean_fun$builtin_id %||% ""
  sigmoid <- optimized && kind %in% c("logistic", "gompertz", "logistic_joint")
  blocks <- NULL
  if (sigmoid && fix_var && identical(solver, "henderson")) {
    blocks <- tryCatch(henderson_inputs(
      cache, K, phi, gamma, tau2, n_time, resid_cov, resid_rho, random_cov,
      random_rho, TRUE
    ), error = function(e) NULL)
  }
  lean <- isTRUE(scan_only) && !is.null(blocks) &&
    kind != "logistic_joint" && identical(convergence_metric, "theta_max") &&
    !isTRUE(relative_theta) && !is.finite(tol_ml) && !isTRUE(verbose)
  previous_curve <- NULL
  reordered_solve <- FALSE
  first <- 1L
  reml_scope <- NULL
  prefix_key <- NULL
  safe_prefix <- FALSE
  if (isTRUE(.null_request)) {
    .reuse_state$scan <- NULL
    if (reuse_enabled() && optimized && !fix_var && !reml_fallback &&
        identical(reml_engine_used, "henderson") && deterministic_model(mean_fun, resid_cov)) {
      mean_key <- if (identical(mean_fun$family, "lop"))
        mean_fun[c("family", "degree", "scale_index", "par_names")] else mean_fun
      prefix_key <- list(pheno, t, Xfix, K, mean_key, resid_cov, random_cov,
        theta_mat, phi, gamma, tau2, resid_rho, random_rho, var_init, fix_tau3,
        fixed_effect_mask, tau2_lower, tau2_upper, solver, reml_engine_used,
        reml_every, reml_stop_after, damp_alpha, convergence_metric,
        tol_theta, tol_ml, tol_curve, relative_theta, theta_quantile, theta_max_multiplier)
      safe_prefix <- TRUE
    }
    prior <- take_null_prefix(prefix_key, max_outer, max_reml_optim)
    if (!is.null(prior)) {
      first <- prior$it + 1L
      theta_mat <- last_theta <- prior$theta
      phi <- prior$phi
      gamma <- prior$gamma
      tau2 <- prior$tau2
      resid_rho <- prior$resid_rho
      random_rho <- prior$random_rho
      previous_b_hat <- prior$b
      previous_ml_nll <- prior$ml
      previous_curve <- prior$curve
      reml_status <- prior$status
      reordered_solve <- prior$reordered
      .reuse_state$pending <- prior
    }
    on.exit(record_reml(reml_scope, first - 1L), add = TRUE)
  }
  for (it in seq_len(max_outer)) {
    if (it < first) next
    n_iter <- it
    shared <- it == 1L && fix_var && isTRUE(first_step$ok) &&
      identical(solver, "henderson")
    direct <- NULL
    if (!shared && !is.null(blocks) && identical(solver, "henderson")) {
      started <- proc.time()[["elapsed"]]
      direct <- curve_block_solve(
        blocks, pheno, t, theta_mat, Xfix, fixed_effect_mask, kind,
        coef_only = lean && it < as.integer(max_outer),
        stop_tol = tol_theta, damp = damp_alpha
      )
      timing["solve_sec"] <- timing["solve_sec"] + proc.time()[["elapsed"]] - started
    }
    if (!shared && is.null(direct)) {
      t_linearize <- proc.time()[["elapsed"]]
      lin <- build_linearized_mats(
        pheno, t, theta_mat, Xfix,
        mean_fun = mean_fun, fixed_effect_mask = fixed_effect_mask,
        optimized = optimized
      )
      Xstar <- lin$Xstar
      Zstar <- lin$Zstar
      ytil <- lin$ytil
      timing["linearize_sec"] <- timing["linearize_sec"] + proc.time()[["elapsed"]] - t_linearize
    }

    do_reml <- !fix_var && (it == 1L || (it <= reml_stop_after && ((it - 1L) %% reml_every == 0L)))
    if (do_reml) {
      t_reml <- proc.time()[["elapsed"]]
      if (extended) {
        v0 <- c(resid_rho, log(tau2))
        lower <- c(resid_cov$lower, log(tau2_lower))
        upper <- c(resid_cov$upper, log(tau2_upper))
      } else if (resid_kind == "sad1_sum") {
        v0 <- c(stats::qlogis(phi[1]), log(gamma[1]), stats::qlogis(phi[2]), log(gamma[2]), log(tau2))
        lower <- c(stats::qlogis(1e-4), log(1e-4), stats::qlogis(1e-4), log(1e-4), log(tau2_lower))
        upper <- c(stats::qlogis(0.98), log(10), stats::qlogis(0.98), log(10), log(tau2_upper))
      } else if (resid_kind %in% joint_sad_kinds()) {
        if (is.null(fixed_phi)) {
          v0 <- c(stats::qlogis(phi[1]), log(gamma[1]), log(gamma[2]), log(tau2))
          lower <- c(stats::qlogis(1e-4), log(1e-4), log(1e-4), log(tau2_lower))
          upper <- c(stats::qlogis(phi_upper), log(10), log(10), log(tau2_upper))
        } else {
          v0 <- c(log(gamma[1]), log(gamma[2]), log(tau2))
          lower <- c(log(1e-4), log(1e-4), log(tau2_lower))
          upper <- c(log(10), log(10), log(tau2_upper))
        }
      } else {
        v0 <- c(stats::qlogis(phi[1]), log(gamma[1]), log(tau2))
        lower <- c(stats::qlogis(1e-4), log(1e-4), log(tau2_lower))
        upper <- c(stats::qlogis(0.98), log(10), log(tau2_upper))
      }
      if (identical(resid_kind, "sad1_shared_phi_separate_gamma_correlated")) {
        v0 <- c(v0, atanh(resid_rho))
        lower <- c(lower, atanh(-resid_rho_upper))
        upper <- c(upper, atanh(resid_rho_upper))
      }
      if (random_kind %in% c("paired_environment", "paired_environment_shared", "unstructured")) {
        v0 <- c(v0, atanh(random_rho))
        lower <- c(lower, rep(atanh(-random_rho_upper), length(random_rho)))
        upper <- c(upper, rep(atanh(random_rho_upper), length(random_rho)))
      }
      cache_objective <- isTRUE(.null_request) && optimized &&
        identical(reml_engine_used, "henderson") &&
        !identical(resid_kind, "custom") && !identical(resid_cov$temporal$kind, "custom")
      if (cache_objective && is.null(reml_scope))
        reml_scope <- new_reml_scope(n, length(v0))
      run_reml_optim <- function(engine_name) {
        control <- list(maxit = max_reml_optim)
        if (!identical(engine_name, "henderson") &&
            isTRUE((random_cov$logdet_penalty %||% 0) > 0))
          stop("Penalized covariance fitting requires the Henderson score.", call. = FALSE)
        if (identical(random_kind, "unstructured") && p >= 2L) {
          control$fnscale <- n * n_time
          if (identical(engine_name, "henderson") &&
              resid_kind %in% c("sad1", joint_sad_kinds())) {
            score <- make_full_score(ytil, Xstar, Zstar, n, n_time, p,
                                     resid_cov, random_cov, henderson_context)
            control <- full_score_controls(n, n_time, p, v0, resid_cov,
                                           random_cov, max_reml_optim)
            ans <- stats::optim(v0, function(x) score(x)$value,
                                gr = function(x) score(x)$gradient,
                                method = "L-BFGS-B", lower = lower, upper = upper,
                                control = control)
            if (isTRUE(verbose)) message(sprintf(
              "[outer %d] non-centred REML: %d evaluations, objective %.10g, code %d",
              it, ans$counts[1], ans$value, ans$convergence))
            return(ans)
          }
        }
        if (extended) {
          control$ndeps <- rep(1e-5, length(v0))
        }
        if (identical(resid_kind, "custom") || identical(resid_cov$temporal$kind, "custom")) {
          j <- if (resid_kind == "custom") seq_along(resid_rho) else resid_cov$shape
          control$parscale <- rep(1, length(v0))
          control$parscale[j] <- ifelse(resid_rho[j] == 0, 1, abs(resid_rho[j]))
        }
        args <- list(ytil = ytil, Xstar = Xstar, Zstar = Zstar, K = K, n = n,
                     n_time = n_time, p = p, resid_cov = resid_cov, random_cov = random_cov,
                     reml_engine = engine_name, henderson_context = henderson_context)
        eval_one <- if (cache_objective && identical(engine_name, "henderson")) {
          args["K"] <- list(NULL)
          make_reml_objective(reml_scope, reml_nll, args, lower, upper,
                              ndeps = control$ndeps %||% 0.001)
        } else function(x) do.call(reml_nll, c(list(x), args))
        initial_value <- eval_one(v0)
        if (!is.finite(initial_value) || initial_value >= 1e29) return(NULL)
        objective <- if (extended) function(x) {
          tryCatch(eval_one(x), error = function(e) 1e30)
        } else eval_one
        tryCatch(
          stats::optim(
            par = v0, fn = objective,
            method = "L-BFGS-B",
            lower = lower,
            upper = upper,
            control = control
          ),
          error = function(e) NULL
        )
      }

      t_engine <- proc.time()[["elapsed"]]
      opt <- run_reml_optim(reml_engine_used)
      engine_elapsed <- proc.time()[["elapsed"]] - t_engine
      timing[paste0("reml_", reml_engine_used, "_sec")] <-
        timing[paste0("reml_", reml_engine_used, "_sec")] + engine_elapsed

      opt_valid <- !is.null(opt) && is.list(opt) && all(is.finite(opt$par)) &&
        is.finite(opt$value) && opt$value < 1e29
      if (identical(reml_engine_used, "henderson") && !isTRUE(opt_valid)) {
        reml_engine_used <- "dense"
        reml_fallback <- TRUE
        reml_fallback_reason <- "Henderson REML initial objective or optimization result was invalid"
        solver <- if (identical(resid_kind, "sad1")) "cpp_dense" else "R_dense"
        t_dense <- proc.time()[["elapsed"]]
        opt <- run_reml_optim("dense")
        timing["reml_dense_sec"] <- timing["reml_dense_sec"] +
          proc.time()[["elapsed"]] - t_dense
        opt_valid <- !is.null(opt) && is.list(opt) && all(is.finite(opt$par)) &&
          is.finite(opt$value) && opt$value < 1e29
      }

      if (safe_prefix)
        safe_prefix <- !reml_fallback && isTRUE(opt_valid) && isTRUE(opt$convergence == 0L)
      if (isTRUE(opt_valid)) {
        reml_status <- opt$convergence
        parsed <- parse_var_vec(
          opt$par, p = p, resid_cov = resid_cov, random_cov = random_cov
        )
        phi <- parsed$phi
        gamma <- parsed$gamma
        tau2 <- pmin(pmax(parsed$tau2, tau2_lower), tau2_upper)
        resid_rho <- parsed$resid_rho
        random_rho <- parsed$random_rho
        if (fix_tau3 && p >= 3) tau2[3] <- 1e-6
      } else if (extended || identical(random_kind, "unstructured")) {
        stop("No valid REML solution for residual model ", resid_kind,
             " at outer iteration ", it, ".", call. = FALSE)
      } else if (isTRUE(verbose)) {
        message(sprintf("[outer %d] REML optimization failed; reusing previous variance parameters.", it))
      }
      timing["reml_sec"] <- timing["reml_sec"] + proc.time()[["elapsed"]] - t_reml
    }

    t_solve <- proc.time()[["elapsed"]]
    sol <- if (shared) first_step else if (!is.null(direct)) direct else solve_lmm(
      ytil, Xstar, Zstar, K, phi, gamma, tau2, n_time,
      cache = cache, fixed_variance = fix_var,
      solver = solver,
      resid_cov = resid_cov,
      resid_rho = resid_rho,
      random_cov = random_cov,
      random_rho = random_rho
    )
    timing["solve_sec"] <- timing["solve_sec"] + proc.time()[["elapsed"]] - t_solve
    if (identical(solver, "henderson") && !identical(sol$solver %||% "", "henderson")) {
      reml_engine_used <- "dense"
      reml_fallback <- TRUE
      reml_fallback_reason <- sol$error_message %||%
        "Henderson coefficient solve failed and used the dense fallback"
      solver <- sol$solver %||% if (identical(resid_kind, "sad1")) "cpp_dense" else "R_dense"
    }
    if (is.null(sol) || !isTRUE(sol$ok)) {
      return(list(
        theta = theta_mat,
        phi = phi,
        gamma = gamma,
        tau2 = tau2,
        resid_cov = resid_cov,
        resid_par = if (extended) resid_rho,
        resid_rho = if (!extended) resid_rho,
        random_rho = random_rho,
        random_cov = random_cov,
        b_hat = rep(NA_real_, n_fixed),
        u_hat = rep(NA_real_, n * p),
        converged = FALSE,
        usable = FALSE,
        fail_reason = if (!is.null(sol$error_message)) sol$error_message else "solve_lmm failed",
        reml_engine_requested = reml_engine_requested,
        reml_engine_used = reml_engine_used,
        reml_fallback = reml_fallback,
        reml_fallback_reason = reml_fallback_reason,
        timing = timing
      ))
    }

    t_theta <- proc.time()[["elapsed"]]
    if (sigmoid && all(fixed_effect_mask)) {
      theta_new <- update_theta(Xfix, sol$b_hat, sol$u_hat, n, c_dim, p)
    } else {
      theta_new <- update_theta(
        Xfix, sol$b_hat, sol$u_hat, n, c_dim, p,
        fixed_effect_mask = fixed_effect_mask,
        mean_fun = mean_fun
      )
    }
    theta_mat <- (1 - damp_alpha) * last_theta + damp_alpha * theta_new
    colnames(theta_mat) <- mean_fun$par_names
    theta_mat <- mean_fun$clip(theta_mat, t)
    if (isTRUE(relative_theta)) {
      relative_theta_change <- abs(theta_mat - last_theta) / pmax(1, abs(last_theta))
    } else {
      relative_theta_change <- abs(theta_mat - last_theta)
    }
    dtheta <- max(relative_theta_change, na.rm = TRUE)
    reordered_solve <- reordered_solve || isTRUE(sol$blocked)
    guard_stop <- !is.null(first_step) || (reordered_solve && isTRUE(scan_only))
    if (guard_stop && convergence_metric == "theta_max" &&
        is.finite(dtheta) && is.finite(tol_theta) &&
        abs(dtheta - tol_theta) <= 1e-9 * max(1, abs(last_theta))) {
      return(list(usable = FALSE, fail_reason = "ambiguous marker tolerance"))
    }
    if (lean) {
      converged <- is.finite(dtheta) && dtheta < tol_theta
      if ((converged || it == as.integer(max_outer)) && is.null(sol$Vbeta)) {
        sol <- curve_block_solve(blocks, pheno, t, last_theta, Xfix,
                                 fixed_effect_mask, kind)
        if (is.null(sol)) return(list(usable = FALSE, fail_reason = "final solve failed"))
      }
      timing["theta_sec"] <- timing["theta_sec"] + proc.time()[["elapsed"]] - t_theta
      if (converged) break
      last_theta <- theta_mat
      next
    }
    theta_change_quantile <- as.numeric(stats::quantile(
      relative_theta_change, probs = theta_quantile, na.rm = TRUE, names = FALSE
    ))
    theta_change_rms <- sqrt(mean(relative_theta_change^2, na.rm = TRUE))
    fixed_effect_change <- if (is.null(previous_b_hat)) Inf else {
      max(abs(sol$b_hat - previous_b_hat) / pmax(1, abs(previous_b_hat)), na.rm = TRUE)
    }
    progress <- if (sigmoid) tryCatch({
      if (is.null(previous_curve)) {
        previous_curve <- curve_progress_cpp(last_theta, t, kind, matrix(numeric(), 0L, 0L))$mu
      }
      curve_progress_cpp(theta_mat, t, kind, previous_curve)
    }, error = function(e) NULL) else NULL
    if (!is.null(progress)) {
      previous_curve <- progress$mu
      curve_change <- as.numeric(progress$delta) / phenotype_range
    } else {
      previous_curve <- NULL
      curve_change <- vapply(seq_len(n), function(i) {
        max(abs(
          mean_fun$mu(theta_mat[i, ], t) - mean_fun$mu(last_theta[i, ], t)
        ))
      }, numeric(1)) / phenotype_range
    }
    curve_change_max <- max(curve_change, na.rm = TRUE)
    curve_change_quantile <- as.numeric(stats::quantile(
      curve_change, probs = theta_quantile, na.rm = TRUE, names = FALSE
    ))
    current_ml_nll <- sol$ml_nll %||% NA_real_
    ml_change <- if (is.finite(current_ml_nll) && is.finite(previous_ml_nll)) {
      abs(current_ml_nll - previous_ml_nll) / max(1, abs(previous_ml_nll))
    } else {
      Inf
    }
    timing["theta_sec"] <- timing["theta_sec"] + proc.time()[["elapsed"]] - t_theta

    if (isTRUE(verbose) && extended) {
      decoded <- residual_decode(resid_cov, resid_rho)
      message(sprintf(
        "[outer %d] %s(%s) tau2=(%s) dtheta=%.3e qtheta=%.3e dbeta=%.3e qcurve=%.3e",
        it, resid_cov$name, paste(sprintf("%s=%.5g", names(decoded), decoded), collapse = ", "),
        paste(sprintf("%.6f", tau2), collapse = ","),
        dtheta, theta_change_quantile, fixed_effect_change, curve_change_quantile
      ))
    } else if (isTRUE(verbose)) {
      message(sprintf(
        paste0(
          "[outer %d] phi=(%s) gamma=(%s) tau2=(%s)",
          " rhoR=(%s) rhoU=(%s) dtheta=%.3e qtheta=%.3e dbeta=%.3e qcurve=%.3e"
        ),
        it,
        paste(sprintf("%.4f", phi), collapse = ","),
        paste(sprintf("%.4f", gamma), collapse = ","),
        paste(sprintf("%.6f", tau2), collapse = ","),
        paste(sprintf("%.4f", resid_rho %||% numeric()), collapse = ","),
        paste(sprintf("%.4f", random_rho %||% numeric()), collapse = ","),
        dtheta, theta_change_quantile, fixed_effect_change,
        curve_change_quantile
      ))
    }

    if (guard_stop && convergence_metric == "profile_fixed_effects") {
      margins <- c(fixed_effect_change - tol_theta, theta_change_quantile - tol_theta,
                   theta_change_rms - tol_theta, curve_change_quantile - tol_curve,
                   dtheta - theta_max_multiplier * tol_theta, ml_change - tol_ml)
      if (joint_stopping_ambiguous(margins, kind))
        return(list(usable = FALSE, fail_reason = "ambiguous joint stopping criterion"))
    }
    ml_converged <- !is.finite(tol_ml) || (is.finite(ml_change) && ml_change < tol_ml)
    parameter_converged <- if (identical(convergence_metric, "theta_max")) {
      is.finite(dtheta) && dtheta < tol_theta
    } else {
      is.finite(fixed_effect_change) && fixed_effect_change < tol_theta &&
        is.finite(theta_change_quantile) && theta_change_quantile < tol_theta &&
        is.finite(theta_change_rms) && theta_change_rms < tol_theta &&
        is.finite(curve_change_quantile) && curve_change_quantile < tol_curve &&
        is.finite(dtheta) && dtheta < theta_max_multiplier * tol_theta
    }
    if (parameter_converged && ml_converged) {
      converged <- TRUE
      if (isTRUE(.null_request)) .reuse_state$pending <- NULL
      break
    }
    previous_ml_nll <- current_ml_nll
    previous_b_hat <- sol$b_hat
    last_theta <- theta_mat
    if (safe_prefix) {
      safe_prefix <- !reml_fallback && identical(sol$solver, "henderson") &&
        is.finite(dtheta) && all(is.finite(theta_mat)) && all(is.finite(sol$b_hat)) &&
        all(is.finite(sol$u_hat)) && is.finite(current_ml_nll)
      if (safe_prefix) .reuse_state$pending <- list(
        key = prefix_key, outer = max_outer, inner = max_reml_optim, it = it,
        theta = theta_mat, phi = phi, gamma = gamma, tau2 = tau2,
        resid_rho = resid_rho, random_rho = random_rho, b = previous_b_hat,
        ml = previous_ml_nll, curve = previous_curve, status = reml_status,
        reordered = reordered_solve)
    }
  }

  if (extended && !is.null(reml_status) && reml_status != 0L) {
    warning("The last REML optimization for ", resid_kind,
            " did not converge (code ", reml_status, ").", call. = FALSE)
  }
  list(
    theta = theta_mat,
    phi = phi,
    gamma = gamma,
    tau2 = tau2,
    resid_cov = resid_cov,
    resid_par = if (extended) resid_rho,
    resid_rho = if (!extended) resid_rho,
    reml_convergence = reml_status,
    random_rho = random_rho,
    random_cov = random_cov,
    tau2_lower = tau2_lower,
    tau2_upper = tau2_upper,
    b_hat = sol$b_hat,
    u_hat = sol$u_hat,
    Vbeta = sol$Vbeta %||% NULL,
    XtVinvX = sol$XtVinvX %||% NULL,
    ml_nll = sol$ml_nll %||% NA_real_,
    mean = mean_fun,
    fixed_effect_mask = fixed_effect_mask,
    coefficient_map = fixed_effect_coefficient_map(
      Xfix, mean_fun, fixed_effect_mask
    ),
    solver = sol$solver %||% solver,
    solver_requested = solver_requested,
    reml_engine_requested = reml_engine_requested,
    reml_engine_used = reml_engine_used,
    reml_fallback = reml_fallback,
    reml_fallback_reason = reml_fallback_reason,
    converged = converged,
    theta_change = dtheta,
    theta_change_quantile = theta_change_quantile,
    theta_change_rms = theta_change_rms,
    fixed_effect_change = fixed_effect_change,
    curve_change_max = curve_change_max,
    curve_change_quantile = curve_change_quantile,
    convergence_metric = convergence_metric,
    theta_quantile = theta_quantile,
    theta_max_multiplier = theta_max_multiplier,
    tol_curve = tol_curve,
    ml_change = ml_change,
    n_iter = n_iter,
    timing = timing,
    usable = TRUE
  )
}

qkfunmap_null <- function(pheno,
                          t,
                          Q = NULL,
                          K,
                          include_intercept = TRUE,
                          max_outer = 20,
                          verbose = TRUE,
                          damp_alpha = 0.2,
                          fix_tau3 = FALSE,
                          fast = FALSE,
                          var_method = c("reml", "fast_reml", "fixed"),
                          var_init = NULL,
                          max_reml_optim = NULL,
                          reml_every = NULL,
                          reml_stop_after = NULL,
                          solver = c("henderson", "cpp_dense", "R_dense"),
                          reml_engine = NULL,
                          mean = mean_logistic(),
                          resid_cov = NULL,
                          random_cov = NULL,
                          ..., optimization = c("auto", "legacy")) {
  optimization <- match.arg(optimization)
  solver <- match.arg(solver)
  pheno <- as.matrix(pheno)
  mean_fun <- resolve_mean_fun(mean, pheno = pheno, index = t)
  var_method <- match.arg(var_method)
  if (isTRUE(fast) && var_method == "reml") var_method <- "fast_reml"
  fast <- identical(var_method, "fast_reml")
  fix_var <- identical(var_method, "fixed")
  if (is.null(var_init)) {
    var_init <- list(phi = 0.8, gamma = 0.1, tau2 = c(0.2, 0.2, 0.2))
  }
  K <- stabilize_kinship(K)
  if (is.null(max_reml_optim)) max_reml_optim <- if (isTRUE(fast)) 20L else 100L
  if (is.null(reml_every)) reml_every <- if (isTRUE(fast)) 2L else 1L
  if (is.null(reml_stop_after)) {
    reml_stop_after <- if (isTRUE(fast)) max(2L, ceiling(max_outer / 2)) else Inf
  }
  if (identical(random_cov$kind, "unstructured")) {
    spec <- full_genetic_spec(mean_fun$npar)
    if (!is.null(random_cov$npar) && !isTRUE(random_cov$npar == spec$npar))
      stop("Wrong genetic covariance dimension.", call. = FALSE)
    random_cov$npar <- spec$npar
    random_cov$rho_upper <- random_cov$rho_upper %||% spec$rho_upper
  }
  Xnull <- make_Xfix(
    snp_vec = NULL,
    Q = Q,
    n = ncol(pheno),
    include_intercept = include_intercept
  )
  fit <- fit_curve_param_LMM(
    pheno = pheno,
    t = t,
    Xfix = Xnull,
    K = K,
    max_outer = max_outer,
    max_reml_optim = max_reml_optim,
    var_init = var_init,
    fix_var = fix_var,
    verbose = verbose,
    damp_alpha = damp_alpha,
    fix_tau3 = fix_tau3,
    reml_every = reml_every,
    reml_stop_after = reml_stop_after,
    solver = solver,
    reml_engine = reml_engine,
    mean_fun = mean_fun,
    resid_cov = resid_cov,
    random_cov = random_cov,
    optimization = optimization,
    cache = NULL, first_step = NULL, scan_only = FALSE, .null_request = TRUE,
    ...
  )
  fit$optimization <- optimization
  fit$Xfix <- Xnull
  fit$Q <- Q
  fit$K <- K
  fit$t <- t
  fit$pheno <- pheno
  fit$include_intercept <- include_intercept
  fit$damp_alpha <- damp_alpha
  fit$fix_tau3 <- fix_tau3
  fit$fast <- fast
  fit$var_method <- var_method
  fit$fix_var <- fix_var
  fit$var_init <- var_init
  fit$max_reml_optim <- max_reml_optim
  fit$reml_every <- reml_every
  fit$reml_stop_after <- reml_stop_after
  fit$solver_requested <- solver
  fit$mean <- mean_fun
  if (is_extended_residual(resid_cov) && isTRUE(fit$usable)) {
    resid_cov$.p3d <- list(
      par = fit$resid_par, Sigma = residual_matrix(resid_cov, fit$resid_par)
    )
  }
  fit$resid_cov <- resid_cov
  fit$random_cov <- random_cov
  class(fit) <- c("mixfunmap_null", "list")
  decorate_genetic_fit(fit)
}

empty_wald_result <- function(mean_fun, snp_effect_parameters = NULL,
                              snp_contrast = NULL, converged = 0) {
  mean_fun <- validate_mean_fun(mean_fun)
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, snp_effect_parameters
  )
  contrast <- resolve_snp_contrast(
    mean_fun, effect_parameters, snp_contrast
  )
  test_df <- if (is.null(contrast)) length(effect_parameters) else nrow(contrast)
  out <- c(
    stats::setNames(rep(NA_real_, mean_fun$npar), paste0("beta", mean_fun$par_names)),
    stats::setNames(NA_real_, paste0("wald", test_df, "df")),
    stats::setNames(NA_real_, paste0("lrt", test_df, "df")),
    wald_pval = NA_real_, lrt_pval = NA_real_, pval = NA_real_,
    converged = converged, outer_converged = 0
  )
  out
}

compute_wald_quadratic <- function(beta, covariance, tolerance = 1e-10) {
  beta <- as.numeric(beta)
  covariance <- as.matrix(covariance)
  d <- length(beta)
  if (!d || !identical(dim(covariance), c(d, d)) ||
      any(!is.finite(beta)) || any(!is.finite(covariance))) {
    return(NA_real_)
  }
  covariance_scale <- max(1, max(abs(covariance)))
  if (max(abs(covariance - t(covariance))) > tolerance * covariance_scale) {
    return(NA_real_)
  }
  covariance <- (covariance + t(covariance)) / 2
  eigenvalues <- tryCatch(
    eigen(covariance, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NULL
  )
  if (is.null(eigenvalues) || length(eigenvalues) != d ||
      any(!is.finite(eigenvalues))) {
    return(NA_real_)
  }
  eigen_scale <- max(1, max(abs(eigenvalues)))
  if (min(eigenvalues) <= tolerance * eigen_scale) return(NA_real_)
  chol_cov <- tryCatch(chol(covariance), error = function(e) NULL)
  if (is.null(chol_cov)) return(NA_real_)
  transformed <- forwardsolve(t(chol_cov), beta)
  statistic <- sum(transformed^2)
  if (is.finite(statistic) && statistic >= 0) statistic else NA_real_
}

compute_snp_wald <- function(pheno, t, Xfix, K, fit_obj, mean_fun = NULL,
                             snp_effect_parameters = NULL,
                             snp_contrast = NULL) {
  if (is.null(mean_fun)) mean_fun <- fit_obj$mean %||% mean_logistic()
  mean_fun <- validate_mean_fun(mean_fun)
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, snp_effect_parameters
  )
  contrast <- resolve_snp_contrast(
    mean_fun, effect_parameters, snp_contrast
  )
  n <- nrow(Xfix)
  p <- mean_fun$npar
  c_dim <- ncol(Xfix)
  n_time <- nrow(pheno)
  fixed_effect_mask <- fit_obj$fixed_effect_mask %||%
    make_snp_fixed_effect_mask(Xfix, mean_fun, effect_parameters)
  fixed_effect_mask <- validate_fixed_effect_mask(
    fixed_effect_mask, Xfix, mean_fun
  )
  coefficient_map <- fixed_effect_coefficient_map(
    Xfix, mean_fun, fixed_effect_mask
  )
  active_snp <- coefficient_map$active & coefficient_map$covariate == "SNP"
  if (sum(active_snp) != length(effect_parameters) ||
      !identical(coefficient_map$parameter[active_snp], effect_parameters)) {
    return(NULL)
  }
  n_fixed <- sum(fixed_effect_mask)

  has_cached <- !is.null(fit_obj$b_hat) &&
    length(fit_obj$b_hat) == n_fixed &&
    (!is.null(fit_obj$Vbeta) || !is.null(fit_obj$XtVinvX))

  if (isTRUE(has_cached)) {
    sol <- list(
      b_hat = fit_obj$b_hat,
      Vbeta = fit_obj$Vbeta,
      XtVinvX = fit_obj$XtVinvX,
      ok = TRUE
    )
  } else {
    lin <- build_linearized_mats(
      pheno, t, fit_obj$theta, Xfix,
      mean_fun = mean_fun,
      fixed_effect_mask = fixed_effect_mask
    )
    sol <- solve_lmm(
      lin$ytil, lin$Xstar, lin$Zstar, K,
      fit_obj$phi, fit_obj$gamma, fit_obj$tau2, n_time,
      solver = fit_obj$solver %||% "henderson",
      resid_cov = fit_obj$resid_cov %||% NULL,
      resid_rho = fit_obj$resid_par %||% fit_obj$resid_rho,
      random_cov = fit_obj$random_cov %||% NULL,
      random_rho = fit_obj$random_rho %||% NULL
    )
    if (!isTRUE(sol$ok)) return(NULL)
  }

  Vbeta <- if (!is.null(sol$Vbeta)) {
    as.matrix(sol$Vbeta)
  } else {
    tryCatch(chol2inv(chol(sol$XtVinvX)), error = function(e) NULL)
  }
  if (is.null(Vbeta)) return(NULL)

  b_full <- expand_fixed_effect_coefficients(
    sol$b_hat, fixed_effect_mask, Xfix, mean_fun
  )
  B <- vec_to_B(b_full, c = c_dim, p = p)
  snp_col_idx <- match("SNP", colnames(Xfix))
  if (is.na(snp_col_idx)) return(NULL)

  beta_snp <- as.numeric(B[snp_col_idx, ])
  names(beta_snp) <- mean_fun$par_names
  beta_active <- beta_snp[effect_parameters]
  idx <- coefficient_map$active_index[active_snp]
  cov_snp <- Vbeta[idx, idx, drop = FALSE]
  if (is.null(contrast)) {
    beta_test <- beta_active
    cov_test <- cov_snp
    test_df <- length(effect_parameters)
  } else {
    beta_test <- as.numeric(contrast %*% beta_active)
    cov_test <- contrast %*% cov_snp %*% t(contrast)
    test_df <- nrow(contrast)
  }
  wald <- if (is.null(contrast) && test_df == p) {
    tryCatch(
      as.numeric(t(beta_test) %*% solve(cov_test, beta_test)),
      error = function(e) NA_real_
    )
  } else {
    compute_wald_quadratic(beta_test, cov_test)
  }
  pval <- if (is.finite(wald)) {
    stats::pchisq(wald, df = test_df, lower.tail = FALSE)
  } else {
    NA_real_
  }

  c(
    stats::setNames(beta_snp, paste0("beta", mean_fun$par_names)),
    stats::setNames(wald, paste0("wald", test_df, "df")),
    pval = pval
  )
}

refresh_p3d_linearized_fit <- function(fit_obj, pheno, t, Xfix, K,
                                       mean_fun = NULL, cache = NULL) {
  if (is.null(mean_fun)) mean_fun <- fit_obj$mean %||% mean_logistic()
  mean_fun <- validate_mean_fun(mean_fun)
  prof <- getOption("mixFunMap.profile")
  if (is.environment(prof)) start <- Sys.time()
  lin <- reference_linearization(
    pheno, t, fit_obj$theta, Xfix,
    mean_fun = mean_fun,
    fixed_effect_mask = fit_obj$fixed_effect_mask %||% NULL,
    optimized = !is.null(cache) && identical(mean_fun$mu, logistic_mu) &&
      identical(mean_fun$jac, logistic_jac) && compatible_logistic_product()
  )
  if (is.environment(prof)) start <- profile_stage(prof, "refresh_linearize", start)
  sol <- solve_lmm(
    lin$ytil, lin$Xstar, lin$Zstar, K,
    fit_obj$phi, fit_obj$gamma, fit_obj$tau2, nrow(pheno),
    solver = fit_obj$solver %||% "henderson",
    resid_cov = fit_obj$resid_cov %||% NULL,
    resid_rho = fit_obj$resid_par %||% fit_obj$resid_rho,
    random_cov = fit_obj$random_cov %||% NULL,
    random_rho = fit_obj$random_rho %||% NULL,
    cache = cache, fixed_variance = TRUE
  )
  if (is.environment(prof)) profile_stage(prof, "refresh_solve", start)
  if (!isTRUE(sol$ok) || !is.finite(sol$ml_nll %||% NA_real_)) {
    fit_obj$ml_nll <- NA_real_
    fit_obj$p3d_likelihood_refreshed <- FALSE
    return(fit_obj)
  }
  fit_obj$b_hat <- sol$b_hat
  fit_obj$u_hat <- sol$u_hat
  fit_obj$Vbeta <- sol$Vbeta %||% NULL
  fit_obj$XtVinvX <- sol$XtVinvX %||% NULL
  fit_obj$ml_nll <- sol$ml_nll
  fit_obj$solver <- sol$solver %||% fit_obj$solver
  fit_obj$p3d_likelihood_refreshed <- TRUE
  fit_obj
}

marker_var_init <- function(fit) {
  out <- list(phi = fit$phi, gamma = fit$gamma, tau2 = fit$tau2)
  if (identical(fit$resid_cov$kind, "sad1_sum")) {
    out$phi1 <- fit$phi[1L]
    out$phi2 <- fit$phi[2L]
    out$gamma1 <- fit$gamma[1L]
    out$gamma2 <- fit$gamma[2L]
  }
  out$resid_par <- fit$resid_par
  out$resid_rho <- fit$resid_rho
  out$random_rho <- fit$random_rho
  out
}

wald_test_snp <- function(pheno,
                          t,
                          snp_vec,
                          Q,
                          K,
                          fit_null,
                          max_outer_snp = 6,
                          tol_theta = 1e-1,
                          test = c("wald", "p3d_lrt"),
                          verbose = FALSE,
                          include_intercept = TRUE,
                          damp_alpha = 0.2,
                          fix_tau3 = FALSE,
                          solver = c("henderson", "cpp_dense", "R_dense"),
                          mean_fun = NULL,
                          snp_effect_parameters = NULL,
                          snp_contrast = NULL,
                          optimization = "auto", cache = NULL,
                          first_step = NULL) {
  test <- match.arg(test)
  solver <- match.arg(solver)
  if (is.null(mean_fun)) mean_fun <- fit_null$mean %||% mean_logistic()
  mean_fun <- validate_mean_fun(mean_fun)
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, snp_effect_parameters
  )
  contrast <- resolve_snp_contrast(
    mean_fun, effect_parameters, snp_contrast
  )
  if (!is.null(contrast) && !identical(test, "wald")) {
    stop(
      "Linear SNP contrasts are currently implemented for Wald tests only.",
      call. = FALSE
    )
  }
  Xfix <- make_Xfix(
    snp_vec = snp_vec,
    Q = Q,
    n = length(snp_vec),
    include_intercept = include_intercept
  )
  fixed_effect_mask <- make_snp_fixed_effect_mask(
    Xfix, mean_fun, effect_parameters
  )
  if (!is_snp_fixed_effect_estimable(Xfix)) {
    return(empty_wald_result(
      mean_fun, effect_parameters, contrast, converged = 0
    ))
  }

  fit_marker <- function(mode, state, initial) tryCatch({
    fit_curve_param_LMM(
      pheno = pheno,
      t = t,
      Xfix = Xfix,
      K = K,
      max_outer = max_outer_snp,
      tol_theta = tol_theta,
      fix_var = TRUE,
      var_init = marker_var_init(fit_null),
      theta_init = fit_null$theta,
      optimization = mode, cache = state, first_step = initial, scan_only = TRUE,
      verbose = verbose,
      damp_alpha = damp_alpha,
      fix_tau3 = fix_tau3,
      solver = solver,
      mean_fun = mean_fun,
      resid_cov = fit_null$resid_cov %||% NULL,
      random_cov = fit_null$random_cov %||% NULL,
      tau2_lower = fit_null$tau2_lower %||% 1e-6,
      tau2_upper = fit_null$tau2_upper %||% 50,
      fixed_effect_mask = fixed_effect_mask
    )
  }, error = function(e) NULL)

  prof <- getOption("mixFunMap.profile")
  if (is.environment(prof)) stamp <- Sys.time()
  fit1 <- fit_marker(optimization, cache, first_step)
  if (optimization == "auto" && !isTRUE(fit1$usable)) {
    fit1 <- fit_marker("legacy", NULL, NULL)
  }
  if (is.environment(prof)) profile_stage(prof, "marker_iterations", stamp)
  if (is.null(fit1) || !isTRUE(fit1$usable)) {
    return(empty_wald_result(
      mean_fun, effect_parameters, contrast, converged = 0
    ))
  }

  if (identical(test, "p3d_lrt")) {
    fit1 <- refresh_p3d_linearized_fit(
      fit1, pheno, t, Xfix, K, mean_fun = mean_fun, cache = cache$refresh
    )
    if (!isTRUE(fit1$p3d_likelihood_refreshed)) {
      return(empty_wald_result(
        mean_fun, effect_parameters, contrast, converged = 0
      ))
    }
  }

  if (is.environment(prof)) stamp <- Sys.time()
  w <- compute_snp_wald(
    pheno, t, Xfix, K, fit1,
    mean_fun = mean_fun,
    snp_effect_parameters = effect_parameters,
    snp_contrast = contrast
  )
  if (is.environment(prof)) profile_stage(prof, "marker_wald", stamp)
  if (is.null(w)) {
    return(empty_wald_result(
      mean_fun, effect_parameters, contrast, converged = 0
    ))
  }

  test_df <- if (is.null(contrast)) length(effect_parameters) else nrow(contrast)
  null_ml_nll <- fit_null$ml_nll %||% NA_real_
  alt_ml_nll <- fit1$ml_nll %||% NA_real_
  lrt <- if (is.null(contrast) && is.finite(null_ml_nll) && is.finite(alt_ml_nll)) {
    pmax(0, 2 * (null_ml_nll - alt_ml_nll))
  } else {
    NA_real_
  }
  lrt_pval <- if (is.finite(lrt)) {
    stats::pchisq(lrt, df = test_df, lower.tail = FALSE)
  } else {
    NA_real_
  }
  wald_pval <- unname(w["pval"])
  selected_pval <- if (identical(test, "p3d_lrt")) lrt_pval else wald_pval
  w <- w[names(w) != "pval"]
  c(
    w,
    stats::setNames(lrt, paste0("lrt", test_df, "df")),
    wald_pval = wald_pval,
    lrt_pval = lrt_pval,
    pval = selected_pval,
    converged = 1L,
    outer_converged = as.integer(isTRUE(fit1$converged))
  )
}

qkfunmap_scan <- function(fit_null,
                          geno,
                          pheno = NULL,
                          t = NULL,
                          Q = NULL,
                          K = NULL,
                          cores = 1,
                          max_outer_snp = 6,
                          tol_theta = 1e-1,
                          test = c("wald", "p3d_lrt"),
                          include_intercept = NULL,
                          damp_alpha = NULL,
                          fix_tau3 = NULL,
                          solver = NULL,
                          snp_effect_parameters = NULL,
                          snp_contrast = NULL,
                          optimization = NULL) {
  optimization <- optimization %||% fit_null$optimization %||% "auto"
  optimization <- match.arg(optimization, c("auto", "legacy"))
  test <- match.arg(test)
  if (is.null(pheno)) pheno <- fit_null$pheno
  if (is.null(pheno)) stop("pheno is required for scanning.", call. = FALSE)
  if (is.null(t)) t <- fit_null$t
  if (is.null(Q)) Q <- fit_null$Q
  if (is.null(K)) K <- fit_null$K
  if (is.null(include_intercept)) include_intercept <- isTRUE(fit_null$include_intercept)
  if (is.null(damp_alpha)) damp_alpha <- fit_null$damp_alpha %||% 0.2
  if (is.null(fix_tau3)) fix_tau3 <- fit_null$fix_tau3 %||% FALSE
  if (is.null(solver)) solver <- fit_null$solver %||% "henderson"
  mean_fun <- fit_null$mean %||% mean_logistic()
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, snp_effect_parameters
  )
  contrast <- resolve_snp_contrast(
    mean_fun, effect_parameters, snp_contrast
  )
  if (!is.null(contrast) && !identical(test, "wald")) {
    stop(
      "Linear SNP contrasts are currently implemented for Wald tests only.",
      call. = FALSE
    )
  }

  scan_snp_QK(
    snp_mat = geno,
    pheno = pheno,
    t = t,
    Q = Q,
    K = K,
    cores = cores,
    fit_null = fit_null,
    max_outer_snp = max_outer_snp,
    tol_theta = tol_theta,
    test = test,
    include_intercept = include_intercept,
    damp_alpha = damp_alpha,
    fix_tau3 = fix_tau3,
    solver = solver,
    mean = mean_fun,
    snp_effect_parameters = effect_parameters,
    snp_contrast = contrast, optimization = optimization
  )
}

scan_snp_QK <- function(snp_mat,
                        pheno,
                        t,
                        Q,
                        K,
                        cores = 1,
                        max_outer_null = 20,
                        max_outer_snp = 6,
                        tol_theta = 1e-1,
                        test = c("wald", "p3d_lrt"),
                        verbose_null = TRUE,
                        include_intercept = TRUE,
                        damp_alpha = 0.2,
                        fix_tau3 = FALSE,
                        fit_null = NULL,
                        solver = c("henderson", "cpp_dense", "R_dense"),
                        reml_engine = NULL,
                        mean = mean_logistic(),
                        resid_cov = NULL,
                        snp_effect_parameters = NULL,
                        snp_contrast = NULL,
                        optimization = c("auto", "legacy"),
                        .prepared = NULL) {
  optimization <- match.arg(optimization)
  solver <- match.arg(solver)
  test <- match.arg(test)
  pheno <- as.matrix(pheno)
  snp_mat <- as.matrix(snp_mat)
  mean_fun <- resolve_mean_fun(mean, pheno = pheno, index = t)
  effect_parameters <- resolve_snp_effect_parameters(
    mean_fun, snp_effect_parameters
  )
  contrast <- resolve_snp_contrast(
    mean_fun, effect_parameters, snp_contrast
  )
  if (!is.null(contrast) && !identical(test, "wald")) {
    stop(
      "Linear SNP contrasts are currently implemented for Wald tests only.",
      call. = FALSE
    )
  }
  test_df <- if (is.null(contrast)) length(effect_parameters) else nrow(contrast)
  test_spec <- list(
    mode = if (is.null(contrast)) "reduced" else "linear_contrast",
    effect_parameters = effect_parameters,
    excluded_parameters = setdiff(mean_fun$par_names, effect_parameters),
    df = test_df,
    primary_test = test,
    mean_parameters = mean_fun$par_names,
    constrained_beta_value = 0,
    contrast = contrast,
    hypothesis = if (is.null(contrast)) {
      "selected SNP-effect parameters equal zero"
    } else {
      "C %*% beta_SNP equals zero"
    }
  )
  if (is.null(.prepared)) K <- stabilize_kinship(K)

  if (nrow(pheno) != length(t)) stop("pheno must be T x n and nrow(pheno) must equal length(t).", call. = FALSE)
  if (!is.null(Q) && nrow(Q) != ncol(pheno)) stop("nrow(Q) must equal ncol(pheno).", call. = FALSE)
  if (nrow(K) != ncol(pheno) || ncol(K) != ncol(pheno)) stop("K must be n x n.", call. = FALSE)
  if (ncol(snp_mat) != ncol(pheno)) stop("ncol(snp_mat) must equal ncol(pheno).", call. = FALSE)

  if (is.null(fit_null)) {
    fit_null <- qkfunmap_null(
      pheno = pheno,
      t = t,
      Q = Q,
      K = K,
      include_intercept = include_intercept,
      max_outer = max_outer_null,
      verbose = verbose_null,
      damp_alpha = damp_alpha,
      fix_tau3 = fix_tau3,
      solver = solver,
      reml_engine = reml_engine,
      mean = mean_fun,
      resid_cov = resid_cov, optimization = optimization
    )
  }
  if (!is.null(fit_null$mean)) {
    mean_fun <- validate_mean_fun(fit_null$mean)
  }
  if (!is.null(fit_null$resid_cov)) {
    resid_cov <- fit_null$resid_cov
  }

  if (!isTRUE(fit_null$usable)) {
    stop("Null model fitting failed: ", fit_null$fail_reason, call. = FALSE)
  }
  if (is_extended_residual(resid_cov) &&
      (is.null(fit_null$resid_par) ||
       !identical(as.numeric(resid_cov$time), as.numeric(t)))) {
    stop("The scan requires the fitted residual parameters and matching times.",
         call. = FALSE)
  }
  if (is.null(.prepared)) {
    prepared <- automatic_scan_context(fit_null, pheno, t, Q, K, mean_fun,
                                       solver, test, optimization)
    cache <- prepared$cache
    fit_null <- prepared$fit
  } else cache <- .prepared$cache

  scan_one <- function(i, first_step = NULL, dosage = NULL) {
    package_namespace <- base::asNamespace("mixFunMap")
    empty_wald_result <- base::get(
      "empty_wald_result", envir = package_namespace, inherits = FALSE
    )
    wald_test_snp <- base::get(
      "wald_test_snp", envir = package_namespace, inherits = FALSE
    )
    snp_vec <- as.numeric(if (is.null(dosage)) snp_mat[i, ] else dosage)
    if (length(unique(snp_vec[is.finite(snp_vec)])) < 2) {
      return(empty_wald_result(
        mean_fun, effect_parameters, contrast, converged = 0
      ))
    }
    tryCatch({
      wald_test_snp(
        pheno = pheno,
        t = t,
        snp_vec = snp_vec,
        Q = Q,
        K = K,
        fit_null = fit_null,
        max_outer_snp = max_outer_snp,
        tol_theta = tol_theta,
        test = test,
        verbose = FALSE,
        include_intercept = include_intercept,
        damp_alpha = damp_alpha,
        fix_tau3 = fix_tau3,
        solver = solver,
        mean_fun = mean_fun,
        snp_effect_parameters = effect_parameters,
        snp_contrast = contrast,
        optimization = optimization, cache = cache, first_step = first_step
      )
    }, error = function(e) {
      tryCatch(
        empty_wald_result(
          mean_fun, effect_parameters, contrast, converged = 0
        ),
        error = function(empty_error) {
          stop(
            "SNP scan failed ('", conditionMessage(e),
            "') and failure-row construction also failed ('",
            conditionMessage(empty_error), "').",
            call. = FALSE
          )
        }
      )
    })
  }

  scan_environment <- new.env(parent = baseenv())
  worker_bindings <- c(
    "snp_mat", "pheno", "t", "Q", "K", "fit_null", "max_outer_snp",
    "tol_theta", "test", "include_intercept", "damp_alpha", "fix_tau3",
    "solver", "mean_fun", "effect_parameters", "contrast", "optimization", "cache"
  )
  for (name in worker_bindings) {
    assign(name, get(name, envir = environment()), envir = scan_environment)
  }
  environment(scan_one) <- scan_environment

  t_scan <- proc.time()[["elapsed"]]
  id <- if (optimization == "auto") scan_builtin(mean_fun) else "legacy"
  if (id %in% c("logistic", "gompertz") && is.null(mean_fun$builtin_id)) {
    scan_environment$mean_fun$builtin_id <- id
  }
  builtin <- optimization == "auto" && id %in% c("lop", "logistic", "gompertz")
  groups <- marker_groups(snp_mat, builtin)
  eligible <- builtin && !is.null(cache) && test == "wald" && is.null(contrast) &&
    identical(effect_parameters, mean_fun$par_names) && !isTRUE(fix_tau3) &&
    identical(pheno, fit_null$pheno) && identical(t, fit_null$t) &&
    identical(Q, fit_null$Q) && max_outer_snp >= 1L
  if (cores <= 1 || (eligible && id == "lop")) {
    res <- serial_scan(groups$keep, snp_mat, scan_one, fit_null, K, id, eligible,
                       max_outer_snp, tol_theta, damp_alpha, include_intercept, cache)
  } else {
    cl <- parallel::makeCluster(max(1L, min(cores, length(groups$keep))))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    worker_package_path <- tryCatch(
      getNamespaceInfo(asNamespace("mixFunMap"), "path"),
      error = function(e) ""
    )
    worker_use_source <- nzchar(worker_package_path) &&
      file.exists(file.path(worker_package_path, "R", "gompertz_qk.R"))
    worker_library_path <- if (worker_use_source) "" else
      dirname(worker_package_path)
    parallel::clusterExport(
      cl,
      varlist = c(
        "worker_package_path", "worker_use_source", "worker_library_path"
      ),
      envir = environment()
    )
    parallel::clusterEvalQ(cl, {
      library(Matrix)
      if (isTRUE(worker_use_source)) {
        if (!requireNamespace("pkgload", quietly = TRUE)) {
          stop("pkgload is required on PSOCK workers for source-tree scans.")
        }
        pkgload::load_all(
          worker_package_path,
          quiet = TRUE,
          compile = FALSE,
          export_all = FALSE
        )
      } else {
        library(mixFunMap, lib.loc = worker_library_path)
      }
    })
    if (builtin && length(groups$keep)) {
      worker_fit <- fit_null
      worker_fit$mean <- scan_environment$mean_fun
      ans <- pooled_marker_scan(cl, groups$keep, snp_mat, scan_one, worker_fit,
                               K, include_intercept, eligible && length(groups$keep) >= 2L)
      res <- do.call(cbind, ans)
    } else {
      res <- parallel::parSapply(cl, groups$keep, scan_one)
    }
    if (is.null(dim(res)) && length(groups$keep) == 1L) {
      res <- matrix(res, ncol = 1L, dimnames = list(names(res), NULL))
    }
  }
  scan_sec <- proc.time()[["elapsed"]] - t_scan

  beta <- t(res[, groups$restore, drop = FALSE])
  rownames(beta) <- rownames(snp_mat)
  out <- list(
    fit_null = fit_null,
    beta = beta,
    optimization = optimization,
    timing = c(scan_sec = scan_sec),
    test_spec = test_spec
  )
  class(out) <- c("mixfunmap_scan", "list")
  out
}

predict_curve_matrix <- function(theta_mat, t, mean_fun = mean_logistic()) {
  mean_fun <- validate_mean_fun(mean_fun)
  if (identical(mean_fun$builtin_id, "gompertz") && exists("gompertz_mu_matrix_cpp", mode = "function")) {
    fitted_cpp <- tryCatch(
      gompertz_mu_matrix_cpp(as.matrix(theta_mat), as.numeric(t)),
      error = function(e) NULL
    )
    if (!is.null(fitted_cpp)) return(fitted_cpp)
  }
  n <- nrow(theta_mat)
  fitted <- vapply(seq_len(n), function(i) mean_fun$mu(theta_mat[i, ], t), numeric(length(t)))
  if (!is.matrix(fitted)) fitted <- matrix(fitted, nrow = length(t), ncol = n)
  fitted
}

extract_scan_pvals <- function(scan_out,
                               require_converged = FALSE,
                               statistic = c("primary", "wald", "lrt")) {
  statistic <- match.arg(statistic)
  if (is.null(scan_out$beta)) return(numeric(0))
  beta_mat <- as.matrix(scan_out$beta)
  p_column <- switch(
    statistic,
    primary = "pval",
    wald = "wald_pval",
    lrt = "lrt_pval"
  )
  if (!(p_column %in% colnames(beta_mat))) return(numeric(0))
  p <- as.numeric(beta_mat[, p_column])
  if (require_converged) {
    valid_column <- switch(
      statistic,
      primary = if ("valid" %in% colnames(beta_mat)) "valid" else "converged",
      wald = "wald_valid",
      lrt = "lrt_valid"
    )
    if (valid_column %in% colnames(beta_mat)) {
      keep <- as.numeric(beta_mat[, valid_column]) == 1
      keep[is.na(keep)] <- FALSE
      p <- p[keep]
    } else if ("converged" %in% colnames(beta_mat)) {
      keep <- as.numeric(beta_mat[, "converged"]) == 1
      keep[is.na(keep)] <- FALSE
      p <- p[keep]
    }
  }
  p[is.finite(p) & p > 0 & p <= 1]
}
