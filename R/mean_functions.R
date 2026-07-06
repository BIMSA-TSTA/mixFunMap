logistic_mu <- function(theta, time) {
  A <- max(theta[1], 1e-8)
  k <- max(theta[2], 1e-8)
  t0 <- theta[3]

  eta <- -k * (time - t0)
  eta <- pmin(pmax(eta, -60), 60)
  A / (1 + exp(eta))
}

logistic_jac <- function(theta, time) {
  A <- max(theta[1], 1e-8)
  k <- max(theta[2], 1e-8)
  t0 <- theta[3]

  eta <- -k * (time - t0)
  eta <- pmin(pmax(eta, -60), 60)
  s <- exp(eta)
  den <- 1 + s
  den2 <- den^2

  dA <- 1 / den
  dk <- A * s * (time - t0) / den2
  dt0 <- -A * s * k / den2
  cbind(A = dA, K = dk, T0 = dt0)
}

init_logistic <- function(pheno, time) {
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
  k <- max(4 * max_slope / A, 1e-4)

  slope_for_idx <- slope
  slope_for_idx[!is.finite(slope_for_idx)] <- -Inf
  idx <- which.max(slope_for_idx)
  if (!length(idx) || !is.finite(slope_for_idx[idx])) {
    idx <- max(1, floor(length(time) / 2))
  }
  idx <- min(max(idx, 1), length(time))
  t0 <- time[idx]
  if (!is.finite(t0)) t0 <- stats::median(time)

  c(A = A, K = k, T0 = t0)
}

clip_logistic <- function(theta_mat, time) {
  tmin <- min(time)
  tmax <- max(time)
  trng <- diff(range(time))
  if (!is.finite(trng) || trng <= 0) trng <- 1

  theta_mat[, 1] <- pmax(theta_mat[, 1], 1e-4)
  theta_mat[, 2] <- pmax(theta_mat[, 2], 1e-4)
  theta_mat[, 3] <- pmin(pmax(theta_mat[, 3], tmin - 2 * trng), tmax + 2 * trng)
  theta_mat
}

mean_gompertz <- function() {
  out <- list(
    name = "gompertz",
    family = "sigmoid",
    npar = 3L,
    par_names = c("A", "UM", "LAM"),
    mu = gompertz_mu,
    jac = gompertz_jac,
    init = init_gompertz,
    clip = clip_theta
  )
  class(out) <- c("mixfunmap_mean", "list")
  out
}

mean_logistic <- function() {
  out <- list(
    name = "logistic",
    family = "sigmoid",
    npar = 3L,
    par_names = c("A", "K", "T0"),
    mu = logistic_mu,
    jac = logistic_jac,
    init = init_logistic,
    clip = clip_logistic
  )
  class(out) <- c("mixfunmap_mean", "list")
  out
}

mean_sigmoid <- function(family = c("auto", "gompertz", "logistic"),
                         criterion = c("rmse", "r2", "logLik"),
                         tie_tol = 0.01) {
  family <- match.arg(family)
  criterion <- match.arg(criterion)
  if (family == "gompertz") return(mean_gompertz())
  if (family == "logistic") return(mean_logistic())

  out <- list(
    name = "sigmoid_auto",
    auto_type = "sigmoid",
    family = "sigmoid",
    candidates = c("gompertz", "logistic"),
    criterion = criterion,
    tie_tol = tie_tol
  )
  class(out) <- c("mixfunmap_mean_auto", "list")
  out
}

scale_lop_index <- function(index) {
  rng <- range(index, finite = TRUE)
  if (!all(is.finite(rng))) stop("index must contain finite values.", call. = FALSE)
  span <- diff(rng)
  if (!is.finite(span) || span <= 0) return(rep(0, length(index)))
  2 * (index - rng[1]) / span - 1
}

lop_basis <- function(index, degree, scale_index = TRUE) {
  degree <- as.integer(degree[1])
  if (!is.finite(degree) || degree < 0) stop("degree must be a non-negative integer.", call. = FALSE)
  x <- if (isTRUE(scale_index)) scale_lop_index(index) else as.numeric(index)
  B <- matrix(1, nrow = length(x), ncol = degree + 1L)
  if (degree >= 1L) B[, 2L] <- x
  if (degree >= 2L) {
    for (k in 2:degree) {
      B[, k + 1L] <- ((2 * k - 1) * x * B[, k] - (k - 1) * B[, k - 1L]) / k
    }
  }
  colnames(B) <- paste0("L", 0:degree)
  B
}

lop_mu <- function(theta, index, scale_index = TRUE) {
  B <- lop_basis(index, degree = length(theta) - 1L, scale_index = scale_index)
  as.numeric(B %*% theta)
}

lop_jac <- function(theta, index, scale_index = TRUE) {
  lop_basis(index, degree = length(theta) - 1L, scale_index = scale_index)
}

init_lop_degree <- function(pheno, index, degree, scale_index = TRUE) {
  y <- rowMeans(as.matrix(pheno), na.rm = TRUE)
  finite_y <- y[is.finite(y)]
  if (!length(finite_y)) finite_y <- 0
  y[!is.finite(y)] <- stats::median(finite_y, na.rm = TRUE)
  B <- lop_basis(index, degree = degree, scale_index = scale_index)
  fit <- tryCatch(stats::lm.fit(B, y), error = function(e) NULL)
  coef <- if (!is.null(fit) && length(fit$coefficients) == ncol(B)) {
    fit$coefficients
  } else {
    rep(0, ncol(B))
  }
  coef[!is.finite(coef)] <- 0
  names(coef) <- colnames(B)
  coef
}

select_lop_degree <- function(pheno,
                              index,
                              criterion = c("BIC", "AIC"),
                              degree_candidates = 1:6,
                              scale_index = TRUE) {
  criterion <- match.arg(criterion)
  pheno <- as.matrix(pheno)
  y <- rowMeans(pheno, na.rm = TRUE)
  ok <- is.finite(y)
  finite_y <- y[ok]
  if (!length(finite_y)) stop("Cannot select LOP degree: phenotype mean is all NA.", call. = FALSE)
  degree_candidates <- sort(unique(as.integer(degree_candidates)))
  degree_candidates <- degree_candidates[is.finite(degree_candidates) & degree_candidates >= 0]
  degree_candidates <- degree_candidates[degree_candidates < sum(ok)]
  if (!length(degree_candidates)) degree_candidates <- 0L

  fits <- lapply(degree_candidates, function(d) {
    B <- lop_basis(index[ok], degree = d, scale_index = scale_index)
    fit <- tryCatch(stats::lm.fit(B, y[ok]), error = function(e) NULL)
    coef <- if (!is.null(fit) && length(fit$coefficients) == ncol(B)) fit$coefficients else rep(0, ncol(B))
    coef[!is.finite(coef)] <- 0
    fitted <- as.numeric(B %*% coef)
    rss <- sum((y[ok] - fitted)^2)
    n <- sum(ok)
    k <- length(coef)
    sigma2 <- max(rss / max(n, 1), .Machine$double.eps)
    logLik <- -0.5 * n * (log(2 * pi * sigma2) + 1)
    c(
      degree = d,
      npar = k,
      rmse = sqrt(rss / max(n, 1)),
      r2 = {
        sst <- sum((y[ok] - mean(y[ok]))^2)
        if (sst <= 0) NA_real_ else 1 - rss / sst
      },
      logLik = logLik,
      AIC = 2 * k - 2 * logLik,
      BIC = log(max(n, 1)) * k - 2 * logLik
    )
  })
  tab <- as.data.frame(do.call(rbind, fits))
  best_idx <- which.min(tab[[criterion]])
  tab$selected <- seq_len(nrow(tab)) == best_idx
  list(degree = as.integer(tab$degree[best_idx]), model_selection = tab)
}

make_lop_mean <- function(degree,
                          criterion = "BIC",
                          degree_candidates = 1:6,
                          scale_index = TRUE,
                          model_selection = NULL) {
  degree <- as.integer(degree[1])
  par_names <- paste0("L", 0:degree)
  out <- list(
    name = "lop",
    family = "lop",
    degree = degree,
    criterion = criterion,
    degree_candidates = degree_candidates,
    scale_index = scale_index,
    model_selection = model_selection,
    npar = degree + 1L,
    par_names = par_names,
    mu = function(theta, index) lop_mu(theta, index, scale_index = scale_index),
    jac = function(theta, index) lop_jac(theta, index, scale_index = scale_index),
    init = function(pheno, index) init_lop_degree(pheno, index, degree = degree, scale_index = scale_index),
    clip = function(theta_mat, index) {
      colnames(theta_mat) <- par_names
      theta_mat
    }
  )
  class(out) <- c("mixfunmap_mean", "list")
  out
}

mean_lop <- function(degree = "auto",
                     criterion = c("BIC", "AIC"),
                     degree_candidates = 1:6,
                     scale_index = TRUE) {
  criterion <- match.arg(criterion)
  if (identical(degree, "auto")) {
    out <- list(
      name = "lop_auto",
      auto_type = "lop",
      family = "lop",
      criterion = criterion,
      degree_candidates = degree_candidates,
      scale_index = scale_index
    )
    class(out) <- c("mixfunmap_mean_auto", "list")
    return(out)
  }
  make_lop_mean(
    degree = degree,
    criterion = criterion,
    degree_candidates = degree_candidates,
    scale_index = scale_index
  )
}

is_auto_mean <- function(mean) {
  inherits(mean, "mixfunmap_mean_auto")
}

validate_mean_fun <- function(mean) {
  if (!inherits(mean, "mixfunmap_mean")) {
    stop("mean must be created by a mixFunMap mean-function constructor.", call. = FALSE)
  }
  needed <- c("name", "npar", "par_names", "mu", "jac", "init", "clip")
  missing <- needed[!vapply(needed, function(x) !is.null(mean[[x]]), logical(1))]
  if (length(missing)) {
    stop("Invalid mean function; missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (length(mean$par_names) != mean$npar) {
    stop("mean$par_names length must equal mean$npar.", call. = FALSE)
  }
  mean
}

as_mean_fun <- function(mean = mean_gompertz()) {
  if (is.character(mean)) {
    mean <- match.arg(mean[1], c("gompertz", "logistic", "sigmoid", "auto", "lop"))
    if (mean == "gompertz") return(mean_gompertz())
    if (mean == "logistic") return(mean_logistic())
    if (mean == "lop") return(mean_lop())
    return(mean_sigmoid())
  }
  if (is_auto_mean(mean)) return(mean)
  validate_mean_fun(mean)
}

resolve_mean_fun <- function(mean, pheno, index) {
  mean <- as_mean_fun(mean)
  if (!is_auto_mean(mean)) return(mean)

  if (identical(mean$auto_type, "lop")) {
    sel <- select_lop_degree(
      pheno = pheno,
      index = index,
      criterion = mean$criterion,
      degree_candidates = mean$degree_candidates,
      scale_index = mean$scale_index
    )
    out <- make_lop_mean(
      degree = sel$degree,
      criterion = mean$criterion,
      degree_candidates = mean$degree_candidates,
      scale_index = mean$scale_index,
      model_selection = sel$model_selection
    )
    out$selected_by <- mean$criterion
    return(out)
  }

  if (is.null(mean$auto_type) || identical(mean$auto_type, "sigmoid")) {
    sel <- select_sigmoid_family(
      pheno = pheno,
      index = index,
      criterion = mean$criterion,
      tie_tol = mean$tie_tol
    )
    out <- sel$mean
    out$model_selection <- sel$model_selection
    out$selected_by <- mean$criterion
    return(out)
  }

  stop("Unsupported automatic mean-function type: ", mean$auto_type, call. = FALSE)
}

fit_mean_curve_once <- function(mean_fun, y, index) {
  mean_fun <- validate_mean_fun(mean_fun)
  ph <- matrix(y, ncol = 1)
  theta0 <- as.numeric(mean_fun$init(ph, index))

  tmin <- min(index)
  tmax <- max(index)
  trng <- diff(range(index))
  if (!is.finite(trng) || trng <= 0) trng <- 1
  ymax <- max(y, na.rm = TRUE)
  if (!is.finite(ymax)) ymax <- 1

  lower <- rep(-Inf, mean_fun$npar)
  upper <- rep(Inf, mean_fun$npar)
  lower[1] <- 1e-4
  upper[1] <- max(1, ymax * 10)
  lower[2] <- 1e-6
  upper[2] <- if (mean_fun$name == "gompertz") max(1, ymax * 10) else 100
  lower[3] <- tmin - 2 * trng
  upper[3] <- tmax + 2 * trng

  obj <- function(theta) {
    theta_mat <- matrix(theta, nrow = 1)
    theta_mat <- mean_fun$clip(theta_mat, index)
    pred <- mean_fun$mu(theta_mat[1, ], index)
    err <- y - pred
    sum(err[is.finite(err)]^2)
  }

  opt <- tryCatch(
    stats::optim(theta0, obj, method = "L-BFGS-B", lower = lower, upper = upper),
    error = function(e) NULL
  )
  theta <- if (!is.null(opt) && all(is.finite(opt$par))) opt$par else theta0
  theta <- as.numeric(mean_fun$clip(matrix(theta, nrow = 1), index)[1, ])
  pred <- mean_fun$mu(theta, index)
  ok <- is.finite(y) & is.finite(pred)
  rss <- sum((y[ok] - pred[ok])^2)
  n <- sum(ok)
  rmse <- sqrt(rss / max(n, 1))
  sst <- sum((y[ok] - mean(y[ok]))^2)
  r2 <- if (sst <= 0) NA_real_ else 1 - rss / sst
  sigma2 <- max(rss / max(n, 1), .Machine$double.eps)
  logLik <- -0.5 * n * (log(2 * pi * sigma2) + 1)

  list(
    theta = theta,
    fitted = pred,
    metrics = c(
      rss = rss,
      n = n,
      rmse = rmse,
      r2 = r2,
      logLik = logLik,
      AIC = 2 * mean_fun$npar - 2 * logLik,
      BIC = log(max(n, 1)) * mean_fun$npar - 2 * logLik
    )
  )
}

select_sigmoid_family <- function(pheno,
                                  index,
                                  criterion = c("rmse", "r2", "logLik"),
                                  tie_tol = 0.01) {
  criterion <- match.arg(criterion)
  pheno <- as.matrix(pheno)
  y <- rowMeans(pheno, na.rm = TRUE)
  finite_y <- y[is.finite(y)]
  if (!length(finite_y)) stop("Cannot select sigmoid family: phenotype mean is all NA.", call. = FALSE)
  y[!is.finite(y)] <- stats::median(finite_y, na.rm = TRUE)

  candidates <- list(gompertz = mean_gompertz(), logistic = mean_logistic())
  fits <- lapply(candidates, fit_mean_curve_once, y = y, index = index)
  tab <- data.frame(
    family = names(fits),
    rmse = vapply(fits, function(x) x$metrics[["rmse"]], numeric(1)),
    r2 = vapply(fits, function(x) x$metrics[["r2"]], numeric(1)),
    logLik = vapply(fits, function(x) x$metrics[["logLik"]], numeric(1)),
    AIC = vapply(fits, function(x) x$metrics[["AIC"]], numeric(1)),
    BIC = vapply(fits, function(x) x$metrics[["BIC"]], numeric(1)),
    stringsAsFactors = FALSE
  )

  if (criterion == "rmse") {
    best <- tab$family[which.min(tab$rmse)]
    g <- tab$rmse[tab$family == "gompertz"]
    b <- min(tab$rmse, na.rm = TRUE)
    if (is.finite(g) && is.finite(b) && g <= b * (1 + tie_tol)) best <- "gompertz"
  } else {
    metric <- tab[[criterion]]
    best <- tab$family[which.max(metric)]
    g <- metric[tab$family == "gompertz"]
    b <- max(metric, na.rm = TRUE)
    if (is.finite(g) && is.finite(b) && abs(b - g) <= max(abs(b), 1) * tie_tol) best <- "gompertz"
  }

  tab$selected <- tab$family == best
  list(mean = candidates[[best]], model_selection = tab)
}

split_diff_theta <- function(theta) {
  list(env1 = theta[1:3], env2 = theta[4:6])
}

fill_nonfinite_curve <- function(y, label = "curve") {
  finite_y <- y[is.finite(y)]
  if (!length(finite_y)) stop(label, " is all NA or non-finite.", call. = FALSE)
  y[!is.finite(y)] <- stats::median(finite_y, na.rm = TRUE)
  y
}

make_sigmoid_diff_mean <- function(base_mean,
                                   init_theta = NULL,
                                   criterion = "rmse",
                                   model_selection = NULL) {
  base_mean <- validate_mean_fun(base_mean)
  if (!identical(base_mean$family, "sigmoid")) {
    stop("base_mean for sigmoid difference must be Gompertz or logistic.", call. = FALSE)
  }
  par_names <- c(paste0("E1_", base_mean$par_names), paste0("E2_", base_mean$par_names))
  if (is.null(init_theta)) {
    init_theta <- rep(0, length(par_names))
    names(init_theta) <- par_names
  }
  out <- list(
    name = paste0(base_mean$name, "_diff"),
    family = "sigmoid_diff",
    base_family = base_mean$name,
    base_mean = base_mean,
    criterion = criterion,
    model_selection = model_selection,
    npar = length(par_names),
    par_names = par_names,
    mu = function(theta, index) {
      th <- split_diff_theta(theta)
      base_mean$mu(th$env2, index) - base_mean$mu(th$env1, index)
    },
    jac = function(theta, index) {
      th <- split_diff_theta(theta)
      J1 <- base_mean$jac(th$env1, index)
      J2 <- base_mean$jac(th$env2, index)
      out_j <- cbind(-J1, J2)
      colnames(out_j) <- par_names
      out_j
    },
    init = function(pheno, index) {
      init_theta
    },
    clip = function(theta_mat, index) {
      e1 <- base_mean$clip(theta_mat[, 1:3, drop = FALSE], index)
      e2 <- base_mean$clip(theta_mat[, 4:6, drop = FALSE], index)
      out_mat <- cbind(e1, e2)
      colnames(out_mat) <- par_names
      out_mat
    },
    component_mu = function(theta, index) {
      th <- split_diff_theta(theta)
      env1 <- base_mean$mu(th$env1, index)
      env2 <- base_mean$mu(th$env2, index)
      list(env1 = env1, env2 = env2, diff = env2 - env1)
    },
    component_effect = function(theta, beta, index) {
      th <- split_diff_theta(theta)
      be <- split_diff_theta(beta)
      env1 <- base_mean$mu(th$env1 + be$env1, index) - base_mean$mu(th$env1, index)
      env2 <- base_mean$mu(th$env2 + be$env2, index) - base_mean$mu(th$env2, index)
      list(env1 = env1, env2 = env2, diff = env2 - env1)
    }
  )
  class(out) <- c("mixfunmap_mean", "list")
  out
}

select_sigmoid_diff_family <- function(pheno_env1,
                                       pheno_env2,
                                       index,
                                       criterion = c("rmse"),
                                       tie_tol = 0.01) {
  criterion <- match.arg(criterion)
  y1 <- fill_nonfinite_curve(rowMeans(as.matrix(pheno_env1), na.rm = TRUE), "env1 mean curve")
  y2 <- fill_nonfinite_curve(rowMeans(as.matrix(pheno_env2), na.rm = TRUE), "env2 mean curve")
  candidates <- list(gompertz = mean_gompertz(), logistic = mean_logistic())
  rows <- lapply(names(candidates), function(fam) {
    mf <- candidates[[fam]]
    fit1 <- fit_mean_curve_once(mf, y1, index)
    fit2 <- fit_mean_curve_once(mf, y2, index)
    rss_total <- fit1$metrics[["rss"]] + fit2$metrics[["rss"]]
    n_total <- fit1$metrics[["n"]] + fit2$metrics[["n"]]
    data.frame(
      family = fam,
      rmse = sqrt(rss_total / max(n_total, 1)),
      env1_rmse = fit1$metrics[["rmse"]],
      env2_rmse = fit2$metrics[["rmse"]],
      rss = rss_total,
      n = n_total,
      stringsAsFactors = FALSE
    )
  })
  tab <- do.call(rbind, rows)
  best <- tab$family[which.min(tab$rmse)]
  g <- tab$rmse[tab$family == "gompertz"]
  b <- min(tab$rmse, na.rm = TRUE)
  if (is.finite(g) && is.finite(b) && g <= b * (1 + tie_tol)) best <- "gompertz"
  tab$selected <- tab$family == best

  best_mean <- candidates[[best]]
  init1 <- fit_mean_curve_once(best_mean, y1, index)$theta
  init2 <- fit_mean_curve_once(best_mean, y2, index)$theta
  list(
    mean = make_sigmoid_diff_mean(
      best_mean,
      init_theta = c(init1, init2),
      criterion = criterion,
      model_selection = tab
    ),
    model_selection = tab
  )
}

mean_sigmoid_diff <- function(family = c("auto", "gompertz", "logistic"),
                              criterion = c("rmse"),
                              tie_tol = 0.01) {
  family <- match.arg(family)
  criterion <- match.arg(criterion)
  if (family == "gompertz") {
    out <- list(name = "sigmoid_diff_auto", auto_type = "sigmoid_diff", family = "gompertz", criterion = criterion)
  } else if (family == "logistic") {
    out <- list(name = "sigmoid_diff_auto", auto_type = "sigmoid_diff", family = "logistic", criterion = criterion)
  } else {
    out <- list(
      name = "sigmoid_diff_auto",
      auto_type = "sigmoid_diff",
      family = "auto",
      candidates = c("gompertz", "logistic"),
      criterion = criterion,
      tie_tol = tie_tol
    )
  }
  class(out) <- c("mixfunmap_diff_mean_auto", "list")
  out
}

resolve_diff_mean_fun <- function(mean,
                                  pheno_env1,
                                  pheno_env2,
                                  index) {
  if (inherits(mean, "mixfunmap_mean") && identical(mean$family, "sigmoid_diff")) return(mean)
  if (is.character(mean)) mean <- mean_sigmoid_diff(family = mean[1])
  if (!inherits(mean, "mixfunmap_diff_mean_auto")) {
    stop("mean must be created by mean_sigmoid_diff() for two-environment difference fits.", call. = FALSE)
  }

  if (identical(mean$family, "auto")) {
    sel <- select_sigmoid_diff_family(
      pheno_env1 = pheno_env1,
      pheno_env2 = pheno_env2,
      index = index,
      criterion = mean$criterion,
      tie_tol = mean$tie_tol
    )
    return(sel$mean)
  }

  base_mean <- if (identical(mean$family, "gompertz")) mean_gompertz() else mean_logistic()
  y1 <- fill_nonfinite_curve(rowMeans(as.matrix(pheno_env1), na.rm = TRUE), "env1 mean curve")
  y2 <- fill_nonfinite_curve(rowMeans(as.matrix(pheno_env2), na.rm = TRUE), "env2 mean curve")
  init1 <- fit_mean_curve_once(base_mean, y1, index)$theta
  init2 <- fit_mean_curve_once(base_mean, y2, index)$theta
  make_sigmoid_diff_mean(
    base_mean,
    init_theta = c(init1, init2),
    criterion = mean$criterion
  )
}
