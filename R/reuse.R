.reuse_state <- new.env(parent = emptyenv())

profile_stage <- function(prof, name, start) {
  end <- Sys.time()
  prof[[name]] <- (prof[[name]] %||% c(calls = 0, seconds = 0)) +
    c(1, as.numeric(end) - as.numeric(start))
  end
}

reference_linearization <- function(pheno, time, theta, Xfix, mean_fun,
                                    fixed_effect_mask = NULL, optimized = FALSE) {
  lin <- build_linearized_mats(pheno, time, theta, Xfix, mean_fun,
                               fixed_effect_mask, optimized)
  if (isTRUE(optimized) && identical(mean_fun$builtin_id, "logistic"))
    lin$Xstar <- lin$Xstar + 0.0
  lin
}

compatible_logistic_product <- function() {
  if (!identical(getOption("matprod"), "default")) return(FALSE)
  if (is.null(.reuse_state$logistic_ok)) {
    .reuse_state$logistic_ok <- tryCatch({
      time <- c(-75, -4.25, -0.1, 0, .2, 1.13, 2.67, 11, 120)
      theta <- rbind(c(7.35, .31, 1.15), c(3.2, .037, -6.7), c(.34, 2.7, .14))
      X <- cbind(1, c(-.32, .117, 0))
      y <- matrix(seq_along(time) / 37, length(time), 3L)
      a <- build_linearized_mats(y, time, theta, X)
      b <- reference_linearization(y, time, theta, X, mean_logistic(), optimized = TRUE)
      all(vapply(names(a), function(k) same_inputs(as.numeric(a[[k]]),
                                                  as.numeric(b[[k]])), logical(1)))
    }, error = function(e) FALSE)
  }
  .reuse_state$logistic_ok
}

reuse_enabled <- function() {
  pid <- Sys.getpid()
  if (!identical(pid, .reuse_state$pid) || !isTRUE(getOption("mixFunMap.reuse", TRUE))) {
    .reuse_state$pending <- .reuse_state$scan <- NULL
    .reuse_state$pid <- pid
  }
  isTRUE(getOption("mixFunMap.reuse", TRUE))
}

same_inputs <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE, attrib.as.set = FALSE)
}

deterministic_model <- function(mf, residual, scan = FALSE) {
  if (identical(residual$kind, "custom") ||
      identical(residual$temporal$kind, "custom")) return(FALSE)
  id <- scan_builtin(mf)
  if (identical(id, "lop")) {
    if (!identical(mf$family, "lop") || length(mf$degree) != 1L ||
        !is.numeric(mf$degree) || !is.finite(mf$degree) || length(mf$scale_index) != 1L)
      return(FALSE)
    ref <- mean_lop(mf$degree, scale_index = mf$scale_index)
    return(all(vapply(c("mu","jac","init","clip"), function(k) {
      fun <- mf[[k]]
      if (!is.function(fun) || !identical(formals(fun), formals(ref[[k]])) ||
          !identical(body(utils::removeSource(fun)), body(utils::removeSource(ref[[k]]))))
        return(FALSE)
      env <- environment(fun)
      all(vapply(c("degree", "scale_index", "par_names"), function(key)
        identical(get0(key, envir=env, inherits=FALSE), ref[[key]]), logical(1)))
    }, logical(1))))
  }
  if (!isTRUE(id %in% c("logistic", "gompertz"))) return(FALSE)
  ref <- if (id == "logistic") mean_logistic() else mean_gompertz()
  fields <- if (scan) c("mu","jac","clip") else c("mu","jac","init","clip")
  all(vapply(fields, function(k)
    identical(mf[[k]], ref[[k]]), logical(1)))
}

record_reml <- function(scope, reused = 0L) {
  .reuse_state$last_reml <- list(
    workers = scope$workers %||% 0L, calls = scope$objective_calls %||% 0L,
    hits = scope$objective_hits %||% 0L, evaluations = scope$evaluations %||% 0L,
    reused_outer = reused, full_sends = scope$full_sends %||% 0L,
    partial_sends = scope$partial_sends %||% 0L
  )
  if (!is.null(scope)) close_reml_scope(scope)
  invisible(NULL)
}

take_null_prefix <- function(key, max_outer, max_inner) {
  old <- .reuse_state$pending
  .reuse_state$pending <- NULL
  if (is.null(old) || is.null(key) || !same_inputs(key, old$key)) return(NULL)
  if (max_outer < old$outer || max_inner < old$inner || max_outer <= old$it ||
      (max_outer == old$outer && max_inner == old$inner)) return(NULL)
  old
}

prime_scan_cache <- function(cache) {
  if (!is.null(cache)) {
    cache$kinship <- tryCatch(henderson_precision_cpp(cache$K), error = function(e) NULL)
    cache$reml <- prepare_henderson_kinship(cache$K)
  }
  invisible(cache)
}

automatic_scan_context <- function(fit, pheno, t, Q, K, mf, solver, test, mode) {
  keep <- reuse_enabled() && identical(mode, "auto") && identical(solver, "henderson") &&
    deterministic_model(mf, fit$resid_cov, scan = TRUE)
  key <- NULL
  if (keep) {
    key <- list(K, pheno, t, Q, mf, solver, mode, test, getOption("matprod"),
                fit[c("theta", "phi", "gamma", "tau2", "Xfix", "fixed_effect_mask",
                      "tau2_lower", "tau2_upper", "fix_tau3",
                      "resid_cov", "resid_par", "resid_rho", "random_cov", "random_rho",
                      "solver")])
    last <- .reuse_state$scan
    if (!is.null(last) && same_inputs(last$key, key)) {
      for (nm in names(last$updates)) fit[[nm]] <- last$updates[[nm]]
      .reuse_state$last_scan <- list(hit = TRUE, refreshes = 0L)
      return(list(fit = fit, cache = last$cache))
    }
  }
  .reuse_state$scan <- NULL
  cache <- new_scan_cache(mode, solver, K)
  if (keep) prime_scan_cache(cache)
  updates <- NULL
  refresh <- identical(test, "p3d_lrt")
  if (refresh) {
    fit <- refresh_p3d_linearized_fit(fit, pheno, t, fit$Xfix, K, mean_fun = mf,
                                     cache = cache$refresh)
    if (!isTRUE(fit$p3d_likelihood_refreshed))
      stop("The null P3D profile likelihood could not be evaluated.", call. = FALSE)
    fields <- c("b_hat", "u_hat", "Vbeta", "XtVinvX", "ml_nll", "solver",
                "p3d_likelihood_refreshed")
    updates <- stats::setNames(lapply(fields, function(nm) fit[[nm]]), fields)
  }
  if (keep) .reuse_state$scan <- list(key = key, cache = cache, updates = updates)
  .reuse_state$last_scan <- list(hit = FALSE, refreshes = as.integer(refresh))
  list(fit = fit, cache = cache)
}
