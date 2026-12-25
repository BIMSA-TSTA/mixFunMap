fixed_tau_reml_nll_dense <- function(par, ytil, Xstar, Zstar, K, n_time, tau2) {
  phi <- pmin(pmax(stats::plogis(par[1]), 1e-4), 0.98)
  gamma <- exp(par[2])
  Sigma <- gamma^2 * sad1_base(phi, n_time)
  val <- tryCatch({
    Xstar <- as.matrix(Xstar)
    V <- build_V(Zstar, K, tau2, Sigma) + diag(1e-8, length(ytil))
    cholV <- chol(V)
    VinvX <- backsolve(cholV, forwardsolve(t(cholV), Xstar))
    Vinvy <- backsolve(cholV, forwardsolve(t(cholV), ytil))
    XtVinvX <- crossprod(Xstar, VinvX) + diag(1e-10, ncol(Xstar))
    cholXt <- chol(XtVinvX)
    beta_hat <- backsolve(cholXt, forwardsolve(t(cholXt), crossprod(Xstar, Vinvy)))
    Py <- Vinvy - VinvX %*% beta_hat
    0.5 * (2 * sum(log(diag(cholV))) + 2 * sum(log(diag(cholXt))) + sum(ytil * Py))
  }, error = function(e) 1e30)
  if (!is.finite(val)) 1e30 else val
}

fixed_tau_reml_nll <- function(par,
                               ytil,
                               Xstar,
                               Zstar,
                               K,
                               n_time,
                               tau2,
                               reml_engine = c("henderson", "dense"),
                               henderson_context = NULL) {
  reml_engine <- match.arg(reml_engine)
  if (identical(reml_engine, "dense")) {
    return(fixed_tau_reml_nll_dense(par, ytil, Xstar, Zstar, K, n_time, tau2))
  }
  if (is.null(henderson_context) || !isTRUE(henderson_context$ok)) return(1e30)

  phi <- pmin(pmax(stats::plogis(par[1]), 1e-4), 0.98)
  gamma <- exp(par[2])
  Sigma <- gamma^2 * sad1_base(phi, n_time)
  block <- tryCatch(reml_henderson_block_cpp(
    as.numeric(ytil), as.matrix(Xstar), Zstar, henderson_context$Kinv,
    henderson_context$logdetK, diag(as.numeric(tau2), nrow = length(tau2)), Sigma
  ), error = function(e) NULL)
  if (length(block) == 1L && is.finite(block) && block < 1e29) return(block)
  val <- tryCatch(
    reml_nll_henderson_cpp(
      y = as.numeric(ytil), X = as.matrix(Xstar), Z = Zstar,
      Kinv = henderson_context$Kinv,
      logdetK = henderson_context$logdetK,
      tau2 = as.numeric(tau2), Sigma = as.matrix(Sigma),
      residual_jitter = 1e-8, fixed_jitter = 1e-10
    ),
    error = function(e) 1e30
  )
  if (!is.finite(val)) 1e30 else val
}

initial_fixed_tau_residual <- function(pheno, index, mean_fun) {
  theta0 <- mean_fun$init(pheno, index)
  residual <- pheno - matrix(mean_fun$mu(theta0, index),
                             nrow = length(index), ncol = ncol(pheno))
  gamma <- stats::sd(as.numeric(residual), na.rm = TRUE)
  if (!is.finite(gamma) || gamma < 1e-4) gamma <- 0.05
  list(phi = 0.5, gamma = gamma)
}

fixed_tau_pass <- function(pheno,
                           index,
                           Q,
                           K,
                           tau2,
                           max_outer = 12L,
                           max_resid_optim = 40L,
                           tol_theta = 0.05,
                           damp_alpha = 0.2,
                           solver = "henderson",
                           reml_engine = NULL,
                           verbose = FALSE,
                           state,
                           strict) {
  mean_fun <- mean_logistic()
  pheno <- as.matrix(pheno)
  K <- stabilize_kinship(K)
  solver_requested <- solver
  reml_engine_requested <- if (is.null(reml_engine)) {
    if (identical(solver, "henderson")) "henderson" else "dense"
  } else {
    match.arg(reml_engine, c("henderson", "dense"))
  }
  reml_engine_used <- reml_engine_requested
  reml_fallback <- FALSE
  reml_fallback_reason <- NULL
  henderson_context <- NULL
  if (identical(reml_engine_used, "henderson")) {
    if (strict && isTRUE(state$kinship$ok) &&
        identical(K, state$kinship_K, num.eq = FALSE)) {
      henderson_context <- state$kinship
    } else {
      henderson_context <- prepare_henderson_kinship(K)
      if (!strict && isTRUE(henderson_context$ok)) {
        state$kinship_K <- K
        state$kinship <- henderson_context
      }
    }
    if (!isTRUE(henderson_context$ok)) {
      reml_engine_used <- "dense"
      solver <- "cpp_dense"
      reml_fallback <- TRUE
      reml_fallback_reason <- paste0(
        "Henderson K factorization failed: ", henderson_context$error_message
      )
    }
  }
  tau2 <- stats::setNames(as.numeric(tau2), mean_fun$par_names)
  if (length(tau2) != mean_fun$npar || any(!is.finite(tau2)) || any(tau2 < 0)) {
    stop("tau2 must contain three fixed non-negative values.", call. = FALSE)
  }

  Xfix <- make_Xfix(snp_vec = NULL, Q = Q, n = ncol(pheno), include_intercept = TRUE)
  if (identical(solver, "henderson") && !same_inputs(K, state$coef_K)) {
    state$coef_K <- K
    state$coef_factor <- tryCatch(henderson_precision_cpp(K), error = function(e) NULL)
  }
  kin <- state$coef_factor
  fast_lin <- identical(solver, "henderson") && compatible_logistic_product()
  theta0 <- mean_fun$init(pheno, index)
  theta <- matrix(theta0, nrow = ncol(pheno), ncol = mean_fun$npar, byrow = TRUE)
  colnames(theta) <- mean_fun$par_names
  theta <- mean_fun$clip(theta, index)
  residual_init <- initial_fixed_tau_residual(pheno, index, mean_fun)
  phi <- residual_init$phi
  gamma <- residual_init$gamma
  sol <- NULL
  converged <- FALSE
  fail_reason <- NA_character_
  timing <- c(
    linearize_sec = 0, resid_reml_sec = 0,
    reml_henderson_sec = 0, reml_dense_sec = 0,
    solve_sec = 0, theta_sec = 0
  )

  first <- 1L
  checkpoint <- state$checkpoint
  if (strict && !is.null(checkpoint) &&
      checkpoint$it < max_outer && checkpoint$inner_limit <= max_resid_optim &&
      !reml_fallback && identical(solver, checkpoint$solver) &&
      identical(reml_engine_used, checkpoint$engine) &&
      identical(K, checkpoint$K, num.eq = FALSE) &&
      identical(Xfix, checkpoint$Xfix, num.eq = FALSE)) {
    theta <- checkpoint$theta
    phi <- checkpoint$phi
    gamma <- checkpoint$gamma
    sol <- checkpoint$sol
    timing <- checkpoint$timing
    first <- checkpoint$it + 1L
    state$reused_outer <- checkpoint$it
  }
  safe_prefix <- !strict && !reml_fallback &&
    identical(solver, "henderson") && identical(reml_engine_used, "henderson")
  for (it in seq.int(first, max_outer)) {
    state$computed_outer <- state$computed_outer + 1L
    old_theta <- theta
    clock <- proc.time()[["elapsed"]]
    lin <- reference_linearization(pheno, index, theta, Xfix, mean_fun = mean_fun,
                                    optimized = fast_lin && identical(solver, "henderson"))
    timing["linearize_sec"] <- timing["linearize_sec"] + proc.time()[["elapsed"]] - clock

    clock <- proc.time()[["elapsed"]]
    v0 <- c(stats::qlogis(phi), log(gamma))
    run_resid_optim <- function(engine_name) {
      lower <- c(stats::qlogis(1e-4), log(1e-4))
      upper <- c(stats::qlogis(0.98), log(10))
      args <- list(ytil = lin$ytil, Xstar = lin$Xstar, Zstar = lin$Zstar,
                   K = K, n_time = nrow(pheno), tau2 = tau2,
                   reml_engine = engine_name, henderson_context = henderson_context)
      objective <- make_reml_objective(
        if (engine_name == "henderson") state$scope else NULL,
        fixed_tau_reml_nll, args, lower, upper)
      initial_value <- objective(v0)
      if (!is.finite(initial_value) || initial_value >= 1e29) return(NULL)
      tryCatch(
        stats::optim(
          par = v0, fn = objective, method = "L-BFGS-B",
          lower = lower, upper = upper,
          control = list(maxit = max_resid_optim)
        ), error = function(e) NULL
      )
    }
    engine_clock <- proc.time()[["elapsed"]]
    opt <- run_resid_optim(reml_engine_used)
    timing[paste0("reml_", reml_engine_used, "_sec")] <-
      timing[paste0("reml_", reml_engine_used, "_sec")] +
      proc.time()[["elapsed"]] - engine_clock
    opt_valid <- !is.null(opt) && all(is.finite(opt$par)) &&
      is.finite(opt$value) && opt$value < 1e29
    if (identical(reml_engine_used, "henderson") && !isTRUE(opt_valid)) {
      reml_engine_used <- "dense"
      solver <- "cpp_dense"
      reml_fallback <- TRUE
      reml_fallback_reason <- "Henderson fixed-tau REML objective or optimization result was invalid"
      dense_clock <- proc.time()[["elapsed"]]
      opt <- run_resid_optim("dense")
      timing["reml_dense_sec"] <- timing["reml_dense_sec"] +
        proc.time()[["elapsed"]] - dense_clock
      opt_valid <- !is.null(opt) && all(is.finite(opt$par)) &&
        is.finite(opt$value) && opt$value < 1e29
    }
    timing["resid_reml_sec"] <- timing["resid_reml_sec"] + proc.time()[["elapsed"]] - clock
    if (!isTRUE(opt_valid)) {
      fail_reason <- if (inherits(opt, "error")) conditionMessage(opt) else "non-finite SAD optimizer"
      break
    }
    phi <- pmin(pmax(stats::plogis(opt$par[1]), 1e-4), 0.98)
    gamma <- exp(opt$par[2])

    clock <- proc.time()[["elapsed"]]
    sol <- NULL
    if (identical(solver, "henderson") && isTRUE(kin$ok)) {
      sol <- tryCatch(solve_fixed_tau_cpp(
        lin$ytil, lin$Xstar, lin$Zstar, kin$inverse, kin$logdet,
        as.numeric(tau2), make_resid_sigma(phi, gamma, nrow(pheno))
      ), error = function(e) NULL)
    }
    if (isTRUE(sol$ok)) sol$solver <- "henderson" else sol <- solve_lmm(
      lin$ytil, lin$Xstar, lin$Zstar, K, phi, gamma, tau2,
      nrow(pheno), solver = solver, resid_cov = NULL
    )
    timing["solve_sec"] <- timing["solve_sec"] + proc.time()[["elapsed"]] - clock
    if (identical(solver, "henderson") && !identical(sol$solver %||% "", "henderson")) {
      reml_engine_used <- "dense"
      solver <- sol$solver %||% "cpp_dense"
      reml_fallback <- TRUE
      reml_fallback_reason <- sol$error_message %||%
        "Henderson coefficient solve failed and used the dense fallback"
    }
    if (!isTRUE(sol$ok)) {
      fail_reason <- sol$error_message %||% "solve_lmm failed"
      break
    }

    clock <- proc.time()[["elapsed"]]
    theta_new <- update_theta(
      Xfix, sol$b_hat, sol$u_hat, ncol(pheno), ncol(Xfix), mean_fun$npar
    )
    theta <- (1 - damp_alpha) * old_theta + damp_alpha * theta_new
    colnames(theta) <- mean_fun$par_names
    theta <- mean_fun$clip(theta, index)
    dtheta <- max(abs(theta - old_theta), na.rm = TRUE)
    timing["theta_sec"] <- timing["theta_sec"] + proc.time()[["elapsed"]] - clock
    if (isTRUE(verbose)) {
      message(sprintf("[fixed tau outer %d] phi=%.4f gamma=%.4f dtheta=%.3e", it, phi, gamma, dtheta))
    }
    safe_prefix <- safe_prefix && !reml_fallback &&
      isTRUE(opt$convergence == 0L) && is.finite(dtheta) &&
      identical(sol$solver, "henderson") && identical(reml_engine_used, "henderson")
    if (safe_prefix) {
      state$checkpoint <- list(
        it = it, inner_limit = max_resid_optim, solver = solver,
        engine = reml_engine_used, K = K, Xfix = Xfix,
        theta = theta, phi = phi, gamma = gamma, sol = sol, timing = timing
      )
    }
    if (is.finite(dtheta) && dtheta < tol_theta) {
      converged <- TRUE
      break
    }
  }

  usable <- !is.null(sol) && isTRUE(sol$ok) && all(is.finite(c(phi, gamma, tau2)))
  fit <- list(
    theta = theta, phi = phi, gamma = gamma, tau2 = tau2,
    b_hat = if (usable) sol$b_hat else rep(NA_real_, ncol(Xfix) * mean_fun$npar),
    u_hat = if (usable) sol$u_hat else rep(NA_real_, ncol(pheno) * mean_fun$npar),
    Vbeta = if (usable) sol$Vbeta %||% NULL else NULL,
    XtVinvX = if (usable) sol$XtVinvX %||% NULL else NULL,
    ml_nll = if (usable) sol$ml_nll %||% NA_real_ else NA_real_,
    mean = mean_fun, solver = if (usable) sol$solver %||% solver else solver,
    solver_requested = solver_requested,
    reml_engine_requested = reml_engine_requested,
    reml_engine_used = reml_engine_used,
    reml_fallback = reml_fallback,
    reml_fallback_reason = reml_fallback_reason,
    converged = converged,
    n_iter = it, timing = timing,
    usable = usable, fail_reason = if (usable) NA_character_ else fail_reason,
    Xfix = Xfix, Q = Q, K = K, t = index, pheno = pheno,
    include_intercept = TRUE, damp_alpha = damp_alpha, fix_tau3 = FALSE,
    fast = FALSE, var_method = "fixed_tau2_resid_reml", fix_var = TRUE,
    var_init = list(phi = phi, gamma = gamma, tau2 = tau2),
    max_reml_optim = max_resid_optim, reml_every = 1L,
    reml_stop_after = Inf, resid_cov = NULL
  )
  class(fit) <- c("mixfunmap_fit", "mixfunmap_null", "list")
  fit
}

fit_fixed_tau_retry <- function(s, cfg, verbose = FALSE) {
  settings <- cfg[["mixfunmap"]] %||% cfg
  limits <- unlist(settings[c("max_outer", "max_resid_optim",
                              "retry_max_outer", "retry_max_resid_optim")],
                   use.names = FALSE)
  if (!is.numeric(limits) || length(limits) != 4L || any(!is.finite(limits)) ||
      any(limits < 1 | limits != floor(limits))) {
    stop("Both passes require positive integer iteration limits.", call. = FALSE)
  }
  tau2 <- s[["tau2"]]
  if (!is.null(tau2)) {
    Q <- s[["Q"]]
    K <- s[["K"]]
    if (is.null(K)) stop("Provide a kinship matrix K.", call. = FALSE)
  } else {
    if (is.null(s$truth$tau2_fit)) {
      stop("Provide three prespecified kinship variances in s$tau2.", call. = FALSE)
    }
    tau2 <- s$truth$tau2_fit
    Q <- if (s$truth$has_Q) s$Q else NULL
    if (s$truth$has_K) {
      K <- s$K
    } else {
      K <- diag(ncol(s$pheno))
      dimnames(K) <- list(colnames(s$pheno), colnames(s$pheno))
    }
  }
  state <- new.env(parent = emptyenv())
  state$reused_outer <- state$computed_outer <- 0L
  .reuse_state$scan <- .reuse_state$pending <- NULL
  state$scope <- new_reml_scope(ncol(s$pheno), 2L)
  on.exit(record_reml(state$scope, state$reused_outer), add = TRUE)
  fit_once <- function(strict) {
    fixed_tau_pass(
      pheno = s$pheno, index = s$index, Q = Q, K = K, tau2 = tau2,
      max_outer = if (strict) settings$retry_max_outer else settings$max_outer,
      max_resid_optim = if (strict) settings$retry_max_resid_optim else settings$max_resid_optim,
      tol_theta = settings$tol_theta, damp_alpha = settings$damp_alpha,
      solver = settings$solver, reml_engine = settings$reml_engine %||% NULL,
      verbose = verbose, state = state, strict = strict
    )
  }
  fit <- fit_once(FALSE)
  retried <- !isTRUE(fit$usable) || !isTRUE(fit$converged)
  if (retried) fit <- fit_once(TRUE)
  if (!isTRUE(fit$usable)) {
    stop("Fixed-tau mixFunMap null fit failed: ", fit$fail_reason, call. = FALSE)
  }
  attr(fit, "fixed_tau_diagnostics") <- list(
    retried = retried, reused_outer = state$reused_outer,
    computed_outer = state$computed_outer
  )
  fit
}
