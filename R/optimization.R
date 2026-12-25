new_solver_cache <- function() new.env(parent = emptyenv())

new_scan_cache <- function(mode, solver, K) {
  if (mode != "auto" || solver != "henderson") return(NULL)
  cache <- new_solver_cache()
  cache$K <- stabilize_kinship(K)
  cache$refresh <- new_solver_cache()
  cache
}

henderson_inputs <- function(cache, K, phi, gamma, tau2, nt, resid_cov,
                             resid_rho, random_cov, random_rho, fixed_variance) {
  if (is.null(cache$kinship)) {
    cache$kinship <- henderson_precision_cpp(K)
  }
  kin <- cache$kinship
  if (!isTRUE(kin$ok)) return(NULL)
  key <- list(nt, phi, gamma, resid_cov, resid_rho, fixed_variance)
  if (!identical(cache$residual_key, key)) {
    S <- make_resid_sigma(phi, gamma, nt, resid_cov, resid_rho)
    band <- isTRUE(fixed_variance) && nt >= 40L &&
      identical(resid_cov$kind %||% "sad1", "sad1") &&
      length(phi) == 1L && length(gamma) == 1L && phi >= 1e-4 && phi <= 0.98
    if (band) {
      res <- list(S = S, inverse = matrix(numeric(), 0L, 0L),
                  logdet = 0, phi = phi, gamma = gamma)
    } else {
      fac <- NULL
      if (isTRUE(fixed_variance) && nt >= 80L && nt %% 2L == 0L &&
          isTRUE(resid_cov$kind %in% joint_sad_kinds()) &&
          length(phi) == 1L && phi >= 1e-4 && phi <= 1 &&
          phi <= (resid_cov$phi_upper %||% 0.999) && nrow(S) == nt) {
        pair <- c(1L, nt %/% 2L + 1L)
        fac <- tryCatch(joint_sad_precision_cpp(nt %/% 2L, phi, S[pair, pair]),
                        error = function(e) NULL)
      }
      if (!isTRUE(fac$ok)) fac <- henderson_precision_cpp(S + diag(1e-8, nt))
      if (!isTRUE(fac$ok)) return(NULL)
      res <- list(S = S, inverse = fac$inverse, logdet = fac$logdet,
                  phi = 0, gamma = 0)
    }
    cache$residual <- res
    cache$residual_key <- key
  }
  gkey <- list(tau2, random_cov, random_rho)
  if (!identical(cache$random_key, gkey)) {
    cache$G <- if (identical(random_cov$kind %||% "diagonal", "diagonal")) {
      diag(tau2, nrow = length(tau2))
    } else make_random_param_cov(tau2, random_cov, random_rho)
    cache$use_factor <- needs_genetic_factor(random_cov, random_rho)
    cache$random_key <- gkey
  }
  list(kin = kin, res = cache$residual, G = cache$G, use_factor = cache$use_factor)
}

cached_henderson <- function(cache, y, X, Z, K, phi, gamma, tau2, nt,
                             resid_cov, resid_rho, random_cov, random_rho,
                             fixed_variance) {
  args <- henderson_inputs(cache, K, phi, gamma, tau2, nt, resid_cov,
                            resid_rho, random_cov, random_rho, fixed_variance)
  if (is.null(args)) return(NULL)
  kin <- args$kin
  res <- args$res
  sol <- solve_henderson_cached_cpp(
    y, X, Z, kin$inverse, kin$logdet, args$G, res$S, res$inverse,
    res$logdet, res$phi, res$gamma
  )
  if (!isTRUE(sol$ok) || !is.finite(sol$ml_nll) ||
      any(!is.finite(sol$b_hat)) || any(!is.finite(sol$u_hat)) ||
      any(!is.finite(sol$Vbeta))) return(NULL)
  sol$solver <- "henderson"
  sol
}

curve_block_solve <- function(args, pheno, time, theta, Xfix, mask, kind,
                              coef_only = FALSE, stop_tol = 0, damp = 1) {
  if (is.null(args) || isTRUE(args$use_factor)) return(NULL)
  r <- args$res
  sol <- tryCatch(solve_curve_blocks_cpp(
    pheno, time, theta, Xfix, mask, kind, args$kin$inverse, args$kin$logdet,
    args$G, r$S, r$inverse, r$logdet, r$phi, r$gamma, coef_only, stop_tol, damp
  ), error = function(e) NULL)
  if (!isTRUE(sol$ok) || any(!is.finite(sol$b_hat)) ||
      any(!is.finite(sol$u_hat))) return(NULL)
  if (is.null(sol$Vbeta)) {
    if (!coef_only) return(NULL)
  } else if (!is.finite(sol$ml_nll) || any(!is.finite(sol$Vbeta))) return(NULL)
  sol$solver <- "henderson"
  sol
}

direct_joint_refresh <- function(fit_obj, fit, Xfix, mask, cache) {
  if (is.null(cache) || !identical(fit$mean$builtin_id, "logistic_joint"))
    return(NULL)
  args <- tryCatch(henderson_inputs(
    cache, fit$K, fit$phi, fit$gamma, fit$tau2, nrow(fit$pheno_joint),
    fit$resid_cov, fit$resid_par %||% fit$resid_rho, fit$random_cov, fit$random_rho, TRUE
  ), error = function(e) NULL)
  curve_block_solve(args, fit$pheno_joint, fit$t_joint, fit_obj$theta, Xfix,
                    mask, "logistic_joint")
}

marker_groups <- function(geno, enabled) {
  rows <- seq_len(nrow(geno))
  all_rows <- list(keep = rows, restore = rows)
  if (!enabled || length(rows) < 2L || !is.numeric(geno) ||
      any(!is.finite(geno))) return(all_rows)
  first <- vctrs::vec_match(geno, geno)
  if (anyNA(first) || !anyDuplicated(first)) return(all_rows)
  keep <- unique(first)
  list(keep = keep, restore = match(first, keep))
}

batch_residual_sigma <- function(fit, nt) {
  if (is_extended_residual(fit$resid_cov)) {
    return(make_resid_sigma(fit$phi, fit$gamma, nt, fit$resid_cov, fit$resid_par))
  }
  if (!identical(fit$resid_cov$kind %||% "sad1", "sad1")) return(NULL)
  phi <- min(max(fit$phi[1L], 1e-4), 0.98)
  gamma <- min(max(fit$gamma[1L], 1e-4), 10)
  make_resid_sigma(phi, gamma, nt)
}

scan_builtin <- function(mf) {
  id <- mf$builtin_id
  if (!is.null(id)) return(id)
  if (identical(mf$family, "lop")) return("lop")
  if (isTRUE(mf$name %in% c("logistic", "gompertz"))) {
    builtin <- if (mf$name == "logistic") mean_logistic() else mean_gompertz()
    if (identical(mf$par_names, builtin$par_names) &&
        all(vapply(c("mu", "jac", "clip"), function(k)
          is.function(mf[[k]]) &&
          identical(formals(mf[[k]]), formals(builtin[[k]])) &&
          identical(body(utils::removeSource(mf[[k]])),
                    body(utils::removeSource(builtin[[k]]))),
          logical(1)))) return(mf$name)
  }
  "custom"
}

scan_first_context <- function(fit, K, intercept, count, cache) {
  key <- list(intercept, getOption("matprod"))
  reuse <- isTRUE(getOption("mixFunMap.reuse", TRUE))
  if (reuse && same_inputs(cache$first$key, key)) {
    old <- cache$first$value
    thin <- first_step_thin(old$k, old$h, nrow(fit$pheno), old$p, count)
    if (identical(thin, identical(old$method, "thin"))) {
      .reuse_state$last_scan$first_hit <- TRUE
      return(old)
    }
  }
  ctx <- fast_first_step_context(fit, K, intercept, n_markers = count)
  if (!is.null(cache) && !is.null(ctx) && reuse &&
      as.numeric(utils::object.size(ctx)) <= 64 * 1024^2) {
    cache$first <- list(key = key, value = ctx)
  }
  .reuse_state$last_scan$first_hit <- FALSE
  ctx
}

serial_scan <- function(indices, geno, one, fit, K, id, eligible,
                        max_outer, tol, damp, intercept, cache = NULL) {
  fit$mean <- fit$mean %||% mean_logistic()
  p <- fit$mean$npar
  plain <- function(i) vapply(i, one, numeric(p + 7L))
  if (!eligible || !length(indices)) return(plain(indices))
  if (id == "lop") {
    G <- if (length(indices) == nrow(geno)) geno else geno[indices, , drop = FALSE]
    tab <- fast_lop_scan(fit, G, K, max_outer, tol, damp, intercept, cache)
    if (is.null(tab)) return(plain(indices))
    bad <- which(!is.finite(tab[, 1L]))
    if (length(bad)) tab[bad, ] <- t(plain(indices[bad]))
    return(t(tab))
  }
  if (length(indices) < 2L) return(plain(indices))
  fit$mean$builtin_id <- id
  ctx <- scan_first_context(fit, K, intercept, length(indices), cache)
  if (is.null(ctx)) return(plain(indices))
  ans <- matrix(NA_real_, p + 7L, length(indices))
  for (start in seq.int(1L, length(indices), by = 64L)) {
    ii <- start:min(start + 63L, length(indices))
    steps <- fast_first_steps(fit, geno[indices[ii], , drop = FALSE], K, intercept, ctx)
    block <- vapply(seq_along(ii), function(j) {
      one(indices[ii[j]], if (!is.null(steps)) steps[[j]] else NULL)
    }, numeric(p + 7L))
    if (start == 1L) rownames(ans) <- rownames(block)
    ans[, ii] <- block
  }
  ans
}
