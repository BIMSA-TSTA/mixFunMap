gompertz_mu <- function(theta, time) {
  A <- max(theta[1], 1e-8)
  um <- max(theta[2], 1e-8)
  lam <- theta[3]

  eta <- (4 * um * (lam - time) / A) + 2
  eta <- pmin(pmax(eta, -60), 60)
  A / (1 + exp(eta))
}

gompertz_jac <- function(theta, time) {
  A <- max(theta[1], 1e-8)
  um <- max(theta[2], 1e-8)
  lam <- theta[3]

  eta <- (4 * um * (lam - time) / A) + 2
  eta <- pmin(pmax(eta, -60), 60)
  s <- exp(eta)
  den <- 1 + s
  den2 <- den^2

  dA <- 1 / den + (s / den2) * (4 * um * (lam - time) / A)
  dum <- -(s / den2) * (4 * (lam - time))
  dlam <- -(s / den2) * (4 * um)
  cbind(A = dA, um = dum, lam = dlam)
}

sad1_base <- function(phi, n_time) {
  phi <- min(max(phi, 1e-4), 0.98)
  sigma <- matrix(0, n_time, n_time)
  diag(sigma) <- vapply(seq_len(n_time), function(i) {
    (1 - phi^(2 * i)) / (1 - phi^2)
  }, numeric(1))

  if (n_time > 1) {
    sigma[lower.tri(sigma)] <- unlist(lapply(seq_len(n_time - 1), function(i) {
      phi^seq_len(n_time - i) * diag(sigma)[i]
    }), use.names = FALSE)
  }
  sigma[upper.tri(sigma)] <- t(sigma)[upper.tri(sigma)]
  sigma
}

get_SAD1_base <- sad1_base

init_gompertz <- function(pheno, time) {
  mean0 <- rowMeans(pheno, na.rm = TRUE)
  mean0[!is.finite(mean0)] <- stats::median(mean0[is.finite(mean0)], na.rm = TRUE)

  dt <- diff(time)
  dm <- diff(mean0)
  dt[abs(dt) < 1e-10] <- NA_real_
  slope <- dm / dt
  slope[!is.finite(slope)] <- NA_real_

  A <- max(mean0, na.rm = TRUE)
  if (!is.finite(A)) A <- 1
  A <- max(A, 1e-4)

  um <- max(slope, na.rm = TRUE)
  if (!is.finite(um)) um <- 1e-3
  um <- max(um, 1e-4)

  slope_for_idx <- slope
  slope_for_idx[!is.finite(slope_for_idx)] <- -Inf
  idx <- which.max(slope_for_idx)
  if (!length(idx) || !is.finite(slope_for_idx[idx])) {
    idx <- max(1, floor(length(time) / 2))
  }
  idx <- min(max(idx, 1), length(time))

  lam <- time[idx] - mean0[idx] / um
  if (!is.finite(lam)) lam <- stats::median(time)

  c(A = A, um = um, lam = lam)
}

get_initial_par <- init_gompertz

build_Xstar <- function(J_list, Xfix) {
  n <- nrow(Xfix)
  Xstar_list <- vector("list", n)
  for (i in seq_len(n)) {
    xi <- matrix(Xfix[i, ], nrow = 1)
    Xstar_list[[i]] <- kronecker(J_list[[i]], xi)
  }
  as.matrix(do.call(rbind, Xstar_list))
}

build_Zstar <- function(J_list) {
  Matrix::bdiag(J_list)
}

build_ytil <- function(pheno, time, theta_mat, J_list, mean_fun = mean_gompertz()) {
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

build_linearized_mats <- function(pheno, time, theta_mat, Xfix, mean_fun = mean_gompertz()) {
  mean_fun <- validate_mean_fun(mean_fun)
  if (identical(mean_fun$name, "gompertz") && exists("build_linearized_mats_cpp", mode = "function")) {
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
    Xstar = build_Xstar(J_list, Xfix),
    Zstar = build_Zstar(J_list),
    ytil = build_ytil(pheno, time, theta_mat, J_list, mean_fun = mean_fun)
  )
}

build_V <- function(Zstar, K, tau2, Sigma) {
  p <- length(tau2)
  G <- Matrix::Diagonal(p, x = tau2)
  Kg <- kronecker(K, as.matrix(G))
  Zmat <- as.matrix(Zstar)
  V1 <- as.matrix(Zmat %*% Kg %*% t(Zmat))
  V2 <- kronecker(Matrix::Diagonal(nrow(K), 1), Sigma)
  V1 + as.matrix(V2)
}

make_resid_sigma <- function(phi, gamma, n_time, resid_cov = NULL) {
  kind <- resid_cov$kind %||% "sad1"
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
  (gamma[1]^2) * sad1_base(phi[1], n_time)
}

parse_var_vec <- function(var_vec, p, resid_cov = NULL) {
  kind <- resid_cov$kind %||% "sad1"
  if (kind == "sad1_sum") {
    phi <- c(stats::plogis(var_vec[1]), stats::plogis(var_vec[3]))
    phi <- pmin(pmax(phi, 1e-4), 0.98)
    gamma <- exp(c(var_vec[2], var_vec[4]))
    tau_start <- 5L
  } else {
    phi <- min(max(stats::plogis(var_vec[1]), 1e-4), 0.98)
    gamma <- exp(var_vec[2])
    tau_start <- 3L
  }
  tau2 <- exp(var_vec[seq.int(tau_start, tau_start + p - 1L)])
  list(phi = phi, gamma = gamma, tau2 = tau2, tau_start = tau_start)
}

reml_nll <- function(var_vec, ytil, Xstar, Zstar, K, n, n_time, p, resid_cov = NULL) {
  kind <- resid_cov$kind %||% "sad1"
  if (kind == "sad1" && exists("reml_nll_dense_cpp", mode = "function")) {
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
  parsed <- parse_var_vec(var_vec, p = p, resid_cov = resid_cov)
  phi <- parsed$phi
  gamma <- parsed$gamma
  tau2 <- parsed$tau2
  Sigma <- make_resid_sigma(phi, gamma, n_time, resid_cov = resid_cov)

  val <- tryCatch({
    V <- build_V(Zstar, K, tau2, Sigma)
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

solve_lmm_R_dense <- function(ytil, Xstar, Zstar, K, phi, gamma, tau2, n_time, resid_cov = NULL) {
  tryCatch({
    Xstar <- as.matrix(Xstar)
    p <- length(tau2)
    Sigma <- make_resid_sigma(phi, gamma, n_time, resid_cov = resid_cov)
    V <- build_V(Zstar, K, tau2, Sigma)
    V <- V + diag(1e-8, nrow(V))
    cholV <- chol(V)

    VinvX <- backsolve(cholV, forwardsolve(t(cholV), Xstar))
    Vinvy <- backsolve(cholV, forwardsolve(t(cholV), ytil))

    XtVinvX <- crossprod(Xstar, VinvX)
    XtVinvX <- XtVinvX + diag(1e-10, nrow(XtVinvX))
    cholXt <- chol(XtVinvX)
    b_hat <- backsolve(cholXt, forwardsolve(t(cholXt), crossprod(Xstar, Vinvy)))

    G <- Matrix::Diagonal(p, x = tau2)
    Kg <- kronecker(K, as.matrix(G))
    resid <- as.numeric(ytil - Xstar %*% b_hat)
    Vinv_resid <- backsolve(cholV, forwardsolve(t(cholV), resid))
    Zmat <- as.matrix(Zstar)
    u_hat <- as.numeric(Kg %*% (t(Zmat) %*% Vinv_resid))

    list(b_hat = b_hat, u_hat = u_hat, V = V, XtVinvX = XtVinvX, ok = TRUE)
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
                      resid_cov = NULL) {
  solver <- match.arg(solver)
  Xstar_mat <- as.matrix(Xstar)
  ytil_vec <- as.numeric(ytil)
  can_use_cpp <- is.null(resid_cov) || identical(resid_cov$kind %||% "sad1", "sad1")

  if (can_use_cpp && solver == "henderson" && exists("solve_lmm_henderson_cpp", mode = "function")) {
    out <- tryCatch(
      solve_lmm_henderson_cpp(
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

  out <- solve_lmm_R_dense(ytil_vec, Xstar_mat, Zstar, K, phi, gamma, tau2, n_time, resid_cov = resid_cov)
  out$solver <- "R_dense"
  out
}

vec_to_B <- function(b_vec, c, p) {
  matrix(b_vec, nrow = c, ncol = p, byrow = FALSE)
}

update_theta <- function(Xfix, b_hat, u_hat, n, c, p) {
  B <- vec_to_B(b_hat, c = c, p = p)
  theta_fix <- Xfix %*% B
  theta_u <- matrix(u_hat, nrow = n, ncol = p, byrow = TRUE)
  theta_fix + theta_u
}

clip_theta <- function(theta_mat, time) {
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
                                fix_tau3 = TRUE,
                                reml_every = 1L,
                                reml_stop_after = Inf,
                                solver = c("henderson", "cpp_dense", "R_dense"),
                                mean_fun = mean_gompertz(),
                                resid_cov = NULL) {
  solver <- match.arg(solver)
  mean_fun <- validate_mean_fun(mean_fun)
  pheno <- as.matrix(pheno)
  n_time <- nrow(pheno)
  n <- ncol(pheno)
  c_dim <- ncol(Xfix)
  p <- mean_fun$npar

  if (length(t) != n_time) stop("length(t) must equal nrow(pheno).", call. = FALSE)
  if (nrow(Xfix) != n) stop("nrow(Xfix) must equal ncol(pheno).", call. = FALSE)
  if (nrow(K) != n || ncol(K) != n) stop("K must be n x n.", call. = FALSE)

  K <- stabilize_kinship(K)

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

  phi0 <- var_init$phi %||% var_init$phi1 %||% 0.8
  gamma0 <- var_init$gamma %||% var_init$gamma1 %||% 0.1
  phi <- min(max(phi0[1], 1e-4), 0.98)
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
  }
  if (is.null(var_init$tau2)) var_init$tau2 <- rep(0.2, p)
  if (length(var_init$tau2) < p) var_init$tau2 <- rep(var_init$tau2, length.out = p)
  tau2 <- pmin(pmax(var_init$tau2, 1e-6), 50)
  tau2 <- tau2[seq_len(p)]
  if (fix_tau3 && p >= 3) tau2[3] <- 1e-6

  last_theta <- theta_mat
  sol <- NULL
  converged <- FALSE
  n_iter <- 0L
  timing <- c(linearize_sec = 0, reml_sec = 0, solve_sec = 0, theta_sec = 0)

  reml_every <- as.integer(reml_every)
  if (!is.finite(reml_every) || reml_every < 1L) reml_every <- 1L
  if (is.null(reml_stop_after)) reml_stop_after <- Inf

  for (it in seq_len(max_outer)) {
    n_iter <- it
    t_linearize <- proc.time()[["elapsed"]]
    lin <- build_linearized_mats(pheno, t, theta_mat, Xfix, mean_fun = mean_fun)
    Xstar <- lin$Xstar
    Zstar <- lin$Zstar
    ytil <- lin$ytil
    timing["linearize_sec"] <- timing["linearize_sec"] + proc.time()[["elapsed"]] - t_linearize

    do_reml <- !fix_var && (it == 1L || (it <= reml_stop_after && ((it - 1L) %% reml_every == 0L)))
    if (do_reml) {
      t_reml <- proc.time()[["elapsed"]]
      if (resid_kind == "sad1_sum") {
        v0 <- c(stats::qlogis(phi[1]), log(gamma[1]), stats::qlogis(phi[2]), log(gamma[2]), log(tau2))
        lower <- c(stats::qlogis(1e-4), log(1e-4), stats::qlogis(1e-4), log(1e-4), rep(log(1e-6), p))
        upper <- c(stats::qlogis(0.98), log(10), stats::qlogis(0.98), log(10), rep(log(50), p))
      } else {
        v0 <- c(stats::qlogis(phi[1]), log(gamma[1]), log(tau2))
        lower <- c(stats::qlogis(1e-4), log(1e-4), rep(log(1e-6), p))
        upper <- c(stats::qlogis(0.98), log(10), rep(log(50), p))
      }
      opt <- tryCatch({
        stats::optim(
          par = v0,
          fn = reml_nll,
          ytil = ytil,
          Xstar = Xstar,
          Zstar = Zstar,
          K = K,
          n = n,
          n_time = n_time,
          p = p,
          resid_cov = resid_cov,
          method = "L-BFGS-B",
          lower = lower,
          upper = upper,
          control = list(maxit = max_reml_optim)
        )
      }, error = function(e) NULL)

      if (!is.null(opt) && is.list(opt) && all(is.finite(opt$par))) {
        parsed <- parse_var_vec(opt$par, p = p, resid_cov = resid_cov)
        phi <- parsed$phi
        gamma <- parsed$gamma
        tau2 <- pmin(pmax(parsed$tau2, 1e-6), 50)
        if (fix_tau3 && p >= 3) tau2[3] <- 1e-6
      } else if (isTRUE(verbose)) {
        message(sprintf("[outer %d] REML optimization failed; reusing previous variance parameters.", it))
      }
      timing["reml_sec"] <- timing["reml_sec"] + proc.time()[["elapsed"]] - t_reml
    }

    t_solve <- proc.time()[["elapsed"]]
    sol <- solve_lmm(
      ytil, Xstar, Zstar, K, phi, gamma, tau2, n_time,
      solver = solver,
      resid_cov = resid_cov
    )
    timing["solve_sec"] <- timing["solve_sec"] + proc.time()[["elapsed"]] - t_solve
    if (is.null(sol) || !isTRUE(sol$ok)) {
      return(list(
        theta = theta_mat,
        phi = phi,
        gamma = gamma,
        tau2 = tau2,
        b_hat = rep(NA_real_, c_dim * p),
        u_hat = rep(NA_real_, n * p),
        converged = FALSE,
        usable = FALSE,
        fail_reason = if (!is.null(sol$error_message)) sol$error_message else "solve_lmm failed"
      ))
    }

    t_theta <- proc.time()[["elapsed"]]
    theta_new <- update_theta(Xfix, sol$b_hat, sol$u_hat, n, c_dim, p)
    theta_mat <- (1 - damp_alpha) * last_theta + damp_alpha * theta_new
    colnames(theta_mat) <- mean_fun$par_names
    theta_mat <- mean_fun$clip(theta_mat, t)
    dtheta <- max(abs(theta_mat - last_theta), na.rm = TRUE)
    timing["theta_sec"] <- timing["theta_sec"] + proc.time()[["elapsed"]] - t_theta

    if (isTRUE(verbose)) {
      message(sprintf(
        "[outer %d] phi=(%s) gamma=(%s) tau2=(%s) dtheta=%.3e",
        it,
        paste(sprintf("%.4f", phi), collapse = ","),
        paste(sprintf("%.4f", gamma), collapse = ","),
        paste(sprintf("%.6f", tau2), collapse = ","),
        dtheta
      ))
    }

    if (is.finite(dtheta) && dtheta < tol_theta) {
      converged <- TRUE
      break
    }
    last_theta <- theta_mat
  }

  list(
    theta = theta_mat,
    phi = phi,
    gamma = gamma,
    tau2 = tau2,
    b_hat = sol$b_hat,
    u_hat = sol$u_hat,
    Vbeta = sol$Vbeta %||% NULL,
    XtVinvX = sol$XtVinvX %||% NULL,
    mean = mean_fun,
    solver = sol$solver %||% solver,
    converged = converged,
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
                          fix_tau3 = TRUE,
                          fast = FALSE,
                          var_method = c("reml", "fast_reml", "fixed"),
                          var_init = NULL,
                          max_reml_optim = NULL,
                          reml_every = NULL,
                          reml_stop_after = NULL,
                          solver = c("henderson", "cpp_dense", "R_dense"),
                          mean = mean_gompertz(),
                          resid_cov = NULL,
                          ...) {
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
    mean_fun = mean_fun,
    resid_cov = resid_cov,
    ...
  )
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
  fit$solver <- solver
  fit$mean <- mean_fun
  fit$resid_cov <- resid_cov
  class(fit) <- c("mixfunmap_null", "list")
  fit
}

empty_wald_result <- function(mean_fun, converged = 0) {
  mean_fun <- validate_mean_fun(mean_fun)
  out <- c(
    stats::setNames(rep(NA_real_, mean_fun$npar), paste0("beta", mean_fun$par_names)),
    stats::setNames(NA_real_, paste0("wald", mean_fun$npar, "df")),
    pval = NA_real_,
    converged = converged
  )
  out
}

compute_snp_wald <- function(pheno, t, Xfix, K, fit_obj, mean_fun = NULL) {
  if (is.null(mean_fun)) mean_fun <- fit_obj$mean %||% mean_gompertz()
  mean_fun <- validate_mean_fun(mean_fun)
  n <- nrow(Xfix)
  p <- mean_fun$npar
  c_dim <- ncol(Xfix)
  n_time <- nrow(pheno)

  has_cached <- !is.null(fit_obj$b_hat) &&
    length(fit_obj$b_hat) == c_dim * p &&
    (!is.null(fit_obj$Vbeta) || !is.null(fit_obj$XtVinvX))

  if (isTRUE(has_cached)) {
    sol <- list(
      b_hat = fit_obj$b_hat,
      Vbeta = fit_obj$Vbeta,
      XtVinvX = fit_obj$XtVinvX,
      ok = TRUE
    )
  } else {
    lin <- build_linearized_mats(pheno, t, fit_obj$theta, Xfix, mean_fun = mean_fun)
    sol <- solve_lmm(
      lin$ytil, lin$Xstar, lin$Zstar, K,
      fit_obj$phi, fit_obj$gamma, fit_obj$tau2, n_time,
      solver = fit_obj$solver %||% "henderson",
      resid_cov = fit_obj$resid_cov %||% NULL
    )
    if (!isTRUE(sol$ok)) return(NULL)
  }

  Vbeta <- if (!is.null(sol$Vbeta)) {
    as.matrix(sol$Vbeta)
  } else {
    tryCatch(chol2inv(chol(sol$XtVinvX)), error = function(e) NULL)
  }
  if (is.null(Vbeta)) return(NULL)

  B <- vec_to_B(sol$b_hat, c = c_dim, p = p)
  snp_col_idx <- match("SNP", colnames(Xfix))
  if (is.na(snp_col_idx)) return(NULL)

  beta_snp <- as.numeric(B[snp_col_idx, ])
  idx <- snp_col_idx + (0:(p - 1)) * c_dim
  cov_snp <- Vbeta[idx, idx, drop = FALSE]

  wald <- tryCatch({
    as.numeric(t(beta_snp) %*% solve(cov_snp, beta_snp))
  }, error = function(e) NA_real_)

  pval <- if (is.finite(wald)) stats::pchisq(wald, df = p, lower.tail = FALSE) else NA_real_

  c(
    stats::setNames(beta_snp, paste0("beta", mean_fun$par_names)),
    stats::setNames(wald, paste0("wald", p, "df")),
    pval = pval
  )
}

wald_test_snp <- function(pheno,
                          t,
                          snp_vec,
                          Q,
                          K,
                          fit_null,
                          max_outer_snp = 6,
                          verbose = FALSE,
                          include_intercept = TRUE,
                          damp_alpha = 0.2,
                          fix_tau3 = TRUE,
                          solver = c("henderson", "cpp_dense", "R_dense"),
                          mean_fun = NULL) {
  solver <- match.arg(solver)
  if (is.null(mean_fun)) mean_fun <- fit_null$mean %||% mean_gompertz()
  mean_fun <- validate_mean_fun(mean_fun)
  Xfix <- make_Xfix(
    snp_vec = snp_vec,
    Q = Q,
    n = length(snp_vec),
    include_intercept = include_intercept
  )

  fit1 <- tryCatch({
    resid_kind <- fit_null$resid_cov$kind %||% "sad1"
    var_init_snp <- if (identical(resid_kind, "sad1_sum")) {
      list(
        phi = fit_null$phi[1],
        gamma = fit_null$gamma[1],
        phi1 = fit_null$phi[1],
        gamma1 = fit_null$gamma[1],
        phi2 = fit_null$phi[2],
        gamma2 = fit_null$gamma[2],
        tau2 = fit_null$tau2
      )
    } else {
      list(phi = fit_null$phi[1], gamma = fit_null$gamma[1], tau2 = fit_null$tau2)
    }
    fit_curve_param_LMM(
      pheno = pheno,
      t = t,
      Xfix = Xfix,
      K = K,
      max_outer = max_outer_snp,
      fix_var = TRUE,
      var_init = var_init_snp,
      theta_init = fit_null$theta,
      verbose = verbose,
      damp_alpha = damp_alpha,
      fix_tau3 = fix_tau3,
      solver = solver,
      mean_fun = mean_fun,
      resid_cov = fit_null$resid_cov %||% NULL
    )
  }, error = function(e) NULL)

  if (is.null(fit1) || !isTRUE(fit1$usable)) {
    return(empty_wald_result(mean_fun, converged = 0))
  }

  w <- compute_snp_wald(pheno, t, Xfix, K, fit1, mean_fun = mean_fun)
  if (is.null(w)) {
    return(empty_wald_result(mean_fun, converged = 0))
  }

  c(w, converged = 1)
}

qkfunmap_scan <- function(fit_null,
                          geno,
                          pheno = NULL,
                          t = NULL,
                          Q = NULL,
                          K = NULL,
                          cores = 1,
                          max_outer_snp = 6,
                          include_intercept = NULL,
                          damp_alpha = NULL,
                          fix_tau3 = NULL,
                          solver = NULL) {
  if (is.null(pheno)) pheno <- fit_null$pheno
  if (is.null(pheno)) stop("pheno is required for scanning.", call. = FALSE)
  if (is.null(t)) t <- fit_null$t
  if (is.null(Q)) Q <- fit_null$Q
  if (is.null(K)) K <- fit_null$K
  if (is.null(include_intercept)) include_intercept <- isTRUE(fit_null$include_intercept)
  if (is.null(damp_alpha)) damp_alpha <- fit_null$damp_alpha %||% 0.2
  if (is.null(fix_tau3)) fix_tau3 <- fit_null$fix_tau3 %||% TRUE
  if (is.null(solver)) solver <- fit_null$solver %||% "henderson"
  mean_fun <- fit_null$mean %||% mean_gompertz()

  scan_snp_QK(
    snp_mat = geno,
    pheno = pheno,
    t = t,
    Q = Q,
    K = K,
    cores = cores,
    fit_null = fit_null,
    max_outer_snp = max_outer_snp,
    include_intercept = include_intercept,
    damp_alpha = damp_alpha,
    fix_tau3 = fix_tau3,
    solver = solver,
    mean = mean_fun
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
                        verbose_null = TRUE,
                        include_intercept = TRUE,
                        damp_alpha = 0.2,
                        fix_tau3 = TRUE,
                        fit_null = NULL,
                        solver = c("henderson", "cpp_dense", "R_dense"),
                        mean = mean_gompertz(),
                        resid_cov = NULL) {
  solver <- match.arg(solver)
  pheno <- as.matrix(pheno)
  snp_mat <- as.matrix(snp_mat)
  mean_fun <- resolve_mean_fun(mean, pheno = pheno, index = t)
  K <- stabilize_kinship(K)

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
      mean = mean_fun,
      resid_cov = resid_cov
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

  scan_one <- function(i) {
    snp_vec <- as.numeric(snp_mat[i, ])
    if (length(unique(snp_vec[is.finite(snp_vec)])) < 2) {
      return(empty_wald_result(mean_fun, converged = 0))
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
        verbose = FALSE,
        include_intercept = include_intercept,
        damp_alpha = damp_alpha,
        fix_tau3 = fix_tau3,
        solver = solver,
        mean_fun = mean_fun
      )
    }, error = function(e) {
      empty_wald_result(mean_fun, converged = 0)
    })
  }

  t_scan <- proc.time()[["elapsed"]]
  if (cores <= 1) {
    res <- vapply(seq_len(nrow(snp_mat)), scan_one, numeric(mean_fun$npar + 3L))
  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(
      cl,
      varlist = c(
        "gompertz_mu", "gompertz_jac", "init_gompertz", "sad1_base", "stabilize_kinship",
        "logistic_mu", "logistic_jac", "init_logistic", "clip_logistic",
        "mean_gompertz", "mean_logistic", "validate_mean_fun", "empty_wald_result",
        "scale_lop_index", "lop_basis", "lop_mu", "lop_jac", "split_diff_theta",
        "make_resid_sigma", "parse_var_vec",
        "build_Xstar", "build_Zstar", "build_ytil", "build_linearized_mats", "build_V", "solve_lmm",
        "solve_lmm_R_dense", "vec_to_B", "update_theta", "clip_theta", "fit_curve_param_LMM",
        "make_Xfix", "compute_snp_wald", "wald_test_snp", "pheno", "t",
        "Q", "K", "fit_null", "max_outer_snp", "include_intercept",
        "damp_alpha", "fix_tau3", "snp_mat", "solver", "mean_fun", "resid_cov", "%||%"
      ),
      envir = environment()
    )
    parallel::clusterEvalQ(cl, {
      library(Matrix)
      suppressWarnings(try(library(mixFunMap), silent = TRUE))
    })
    res <- parallel::parSapply(cl, seq_len(nrow(snp_mat)), scan_one)
  }
  scan_sec <- proc.time()[["elapsed"]] - t_scan

  beta <- t(res)
  rownames(beta) <- rownames(snp_mat)
  out <- list(fit_null = fit_null, beta = beta, timing = c(scan_sec = scan_sec))
  class(out) <- c("mixfunmap_scan", "list")
  out
}

predict_curve_matrix <- function(theta_mat, t, mean_fun = mean_gompertz()) {
  mean_fun <- validate_mean_fun(mean_fun)
  if (identical(mean_fun$name, "gompertz") && exists("gompertz_mu_matrix_cpp", mode = "function")) {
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

evaluate_curve_fit <- function(pheno, t, theta_mat, mean_fun = mean_gompertz()) {
  mean_fun <- validate_mean_fun(mean_fun)
  pheno <- as.matrix(pheno)
  if (ncol(pheno) != nrow(theta_mat)) {
    stop("nrow(theta_mat) must equal ncol(pheno).", call. = FALSE)
  }

  fitted <- predict_curve_matrix(theta_mat, t, mean_fun = mean_fun)
  resid <- pheno - fitted
  rmse <- r2 <- numeric(ncol(pheno))

  for (i in seq_len(ncol(pheno))) {
    ok <- is.finite(pheno[, i]) & is.finite(fitted[, i])
    if (!any(ok)) {
      rmse[i] <- NA_real_
      r2[i] <- NA_real_
      next
    }
    err <- pheno[ok, i] - fitted[ok, i]
    rmse[i] <- sqrt(mean(err^2))
    sst <- sum((pheno[ok, i] - mean(pheno[ok, i]))^2)
    r2[i] <- if (sst <= 0) NA_real_ else 1 - sum(err^2) / sst
  }

  list(
    fitted = fitted,
    resid = resid,
    sample_metrics = data.frame(sample = seq_len(ncol(pheno)), rmse = rmse, r2 = r2),
    overall = c(rmse = sqrt(mean(resid[is.finite(resid)]^2)), median_rmse = stats::median(rmse, na.rm = TRUE), median_r2 = stats::median(r2, na.rm = TRUE))
  )
}

extract_scan_pvals <- function(scan_out, require_converged = FALSE) {
  if (is.null(scan_out$beta)) return(numeric(0))
  beta_mat <- as.matrix(scan_out$beta)
  if (!("pval" %in% colnames(beta_mat))) return(numeric(0))
  p <- as.numeric(beta_mat[, "pval"])
  if (require_converged && "converged" %in% colnames(beta_mat)) {
    keep <- as.numeric(beta_mat[, "converged"]) == 1
    keep[is.na(keep)] <- FALSE
    p <- p[keep]
  }
  p[is.finite(p) & p > 0 & p <= 1]
}
