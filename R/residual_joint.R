prepare_joint_residual <- function(mod, index, y1, y2, cov_model) {
  fixed <- isTRUE(mod$fixed_one)
  temporal <- prepare_residual(if (fixed) residual_sad1() else mod, index, y1)
  correlated <- identical(cov_model, "correlated")
  if (mod$kind == "custom") {
    start <- c(log_sd_ratio = 0)
    lower <- c(log_sd_ratio = log(1e-4))
    upper <- c(log_sd_ratio = log(1e4))
    j <- seq_along(temporal$start)
  } else {
    start <- log(c(variance1 = residual_start_variance(y1),
                   variance2 = residual_start_variance(y2)))
    names(start) <- c("log_variance1", "log_variance2")
    lower <- stats::setNames(rep(log(1e-8), 2L), names(start))
    upper <- stats::setNames(rep(log(100), 2L), names(start))
    if (mod$kind == "sad1") {
      temporal$phi_upper <- if (fixed) 1 else 0.999
      temporal$upper[2L] <- temporal$phi_upper
    }
    j <- if (fixed || mod$kind == "iid") integer() else 2L
  }
  if (correlated) {
    start["rho_env"] <- 0
    lower["rho_env"] <- -0.95
    upper["rho_env"] <- 0.95
  }
  if (mod$kind == "custom") {
    for (key in c("start", "lower", "upper")) {
      names(temporal[[key]]) <- paste0("time_", names(temporal[[key]]))
    }
    temporal$par_names <- names(mod$start)
  }
  if (mod$kind == "ar1") {
    for (key in c("start", "lower", "upper")) {
      temporal[[key]][2L] <- atanh(temporal[[key]][2L])
      names(temporal[[key]])[2L] <- "z_rho"
    }
  }
  list(kind = "joint_time", name = mod$name, time = rep(index, 2L),
       temporal = temporal, fixed = fixed, correlated = correlated,
       shape = length(start) + seq_along(j),
       start = c(start, temporal$start[j]), lower = c(lower, temporal$lower[j]),
       upper = c(upper, temporal$upper[j]))
}

joint_residual_decode <- function(spec, par) {
  out <- if (spec$temporal$kind == "custom") {
    c(sd_ratio = exp(par[[1L]]))
  } else c(variance1 = exp(par[[1L]]), variance2 = exp(par[[2L]]))
  if (spec$correlated) out <- c(out, par["rho_env"])
  if (spec$fixed) out <- c(out, phi = 1)
  if (spec$temporal$kind == "ar1") {
    out <- c(out, rho = tanh(unname(par[spec$shape])))
  } else out <- c(out, par[spec$shape])
  out
}

joint_residual_matrix <- function(spec, par) {
  temporal <- spec$temporal
  names(par) <- names(spec$start)
  if (temporal$kind == "custom") {
    names(temporal$start) <- temporal$par_names
    Tmat <- residual_matrix(temporal, par[spec$shape])
    sd <- c(1, exp(par[[1L]]))
  } else {
    rho <- if (spec$fixed) 1 else par[spec$shape]
    if (temporal$kind == "ar1") rho <- tanh(rho)
    Tmat <- residual_time_factor(temporal, rho)
    sd <- exp(par[1:2] / 2)
  }
  rho_env <- if (spec$correlated) par[["rho_env"]] else 0
  kronecker(tcrossprod(unname(sd)) * matrix(c(1, rho_env, rho_env, 1), 2), Tmat)
}

joint_tau_upper <- function(y1, y2, index) {
  yr <- diff(range(c(y1, y2), finite = TRUE))
  tr <- diff(range(index, finite = TRUE))
  c(max(50, 25 * yr^2), 50, max(50, 4 * tr^2))
}

screen_joint_residuals <- function(aligned, auto, cov_model, include_intercept) {
  t <- aligned$index
  y1 <- aligned$phenotypes[[1L]]
  y2 <- aligned$phenotypes[[2L]]
  work <- lapply(list(y1, y2), residual_working_curve, index = t,
                 mean = mean_logistic(), include_intercept = include_intercept)
  theta <- c(work[[1L]]$theta, work[[2L]]$theta)
  B <- make_logistic_joint_mean(theta)$jac(theta, c(t, t))
  X <- make_Xfix(Q = aligned$Q, n = ncol(y1), include_intercept = include_intercept)
  ctx <- residual_fast_context(
    rbind(work[[1L]]$Y, work[[2L]]$Y), B, X,
    stabilize_kinship(stabilize_kinship(aligned$K)),
    tau2_upper = rep(joint_tau_upper(y1, y2, t), 2L)
  )
  specs <- lapply(auto$candidates, prepare_joint_residual, index = t, y1 = y1,
                  y2 = y2, cov_model = cov_model)
  result <- rank_residual_models(ctx, auto$candidates, specs, auto$criterion,
                                 aligned, TRUE, theta)
  result$cov_model <- cov_model
  result
}

compare_residual_models_joint <- function(pheno_env1, pheno_env2, index, Q = NULL, K,
                                          candidates, criterion = c("BIC", "AIC"),
                                          cov_model = c("correlated", "independent"),
                                          include_intercept = TRUE) {
  if (missing(K) || is.null(K)) stop("K is required.", call. = FALSE)
  auto <- residual_auto(candidates, match.arg(criterion))
  aligned <- align_mixfunmap_inputs(
    list(pheno_env1 = pheno_env1, pheno_env2 = pheno_env2), Q = Q, K = K, index = index
  )
  screen_joint_residuals(aligned, auto, match.arg(cov_model), include_intercept)
}
