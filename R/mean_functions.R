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
    family = "sigmoid",
    candidates = c("gompertz", "logistic"),
    criterion = criterion,
    tie_tol = tie_tol
  )
  class(out) <- c("mixfunmap_mean_auto", "list")
  out
}

is_auto_mean <- function(mean) {
  inherits(mean, "mixfunmap_mean_auto")
}

validate_mean_fun <- function(mean) {
  if (!inherits(mean, "mixfunmap_mean")) {
    stop("mean must be created by mean_gompertz(), mean_logistic(), or mean_sigmoid().", call. = FALSE)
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
    mean <- match.arg(mean[1], c("gompertz", "logistic", "sigmoid", "auto"))
    if (mean == "gompertz") return(mean_gompertz())
    if (mean == "logistic") return(mean_logistic())
    return(mean_sigmoid())
  }
  if (is_auto_mean(mean)) return(mean)
  validate_mean_fun(mean)
}

resolve_mean_fun <- function(mean, pheno, index) {
  mean <- as_mean_fun(mean)
  if (!is_auto_mean(mean)) return(mean)

  sel <- select_sigmoid_family(
    pheno = pheno,
    index = index,
    criterion = mean$criterion,
    tie_tol = mean$tie_tol
  )
  out <- sel$mean
  out$model_selection <- sel$model_selection
  out$selected_by <- mean$criterion
  out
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
