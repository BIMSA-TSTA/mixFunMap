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
    builtin_id = "gompertz",
    family = "sigmoid",
    npar = 3L,
    par_names = c("A", "K", "T0"),
    mu = gompertz_mu,
    jac = gompertz_jac,
    init = init_gompertz,
    clip = clip_gompertz
  )
  class(out) <- c("mixfunmap_mean", "list")
  out
}

mean_logistic <- function() {
  out <- list(
    name = "logistic",
    builtin_id = "logistic",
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

mean_custom <- function(mu,
                        jac,
                        init,
                        par_names,
                        clip = NULL,
                        name = "custom") {
  if (!is.function(mu)) stop("mu must be a function(theta, index).", call. = FALSE)
  if (!is.function(jac)) stop("jac must be a function(theta, index).", call. = FALSE)
  if (!is.function(init) && !is.numeric(init)) {
    stop("init must be a numeric parameter vector or function(pheno, index).", call. = FALSE)
  }
  if (!is.character(par_names) || !length(par_names) || anyNA(par_names) ||
      any(!nzchar(par_names)) || anyDuplicated(par_names)) {
    stop("par_names must be a non-empty vector of unique, non-missing names.", call. = FALSE)
  }
  if (!identical(make.names(par_names, unique = FALSE), par_names)) {
    stop("par_names must contain syntactically valid R names.", call. = FALSE)
  }
  name <- as.character(name)[1]
  if (is.na(name) || !nzchar(name)) {
    stop("name must be one non-empty string.", call. = FALSE)
  }
  if (!is.null(clip) && !is.function(clip)) {
    stop("clip must be NULL or a function(theta_mat, index).", call. = FALSE)
  }

  npar <- length(par_names)
  if (is.numeric(init)) {
    init_value <- as.numeric(init)
    if (length(init_value) != npar || any(!is.finite(init_value))) {
      stop("A numeric init must contain one finite value per par_names entry.", call. = FALSE)
    }
    names(init_value) <- par_names
    init <- local({
      value <- init_value
      function(pheno, index) value
    })
  }
  if (is.null(clip)) {
    clip <- local({
      parameter_names <- par_names
      function(theta_mat, index) {
        theta_mat <- as.matrix(theta_mat)
        colnames(theta_mat) <- parameter_names
        theta_mat
      }
    })
  }

  out <- list(
    name = name,
    builtin_id = NULL,
    family = "custom",
    npar = npar,
    par_names = par_names,
    mu = mu,
    jac = jac,
    init = init,
    clip = clip
  )
  class(out) <- c("mixfunmap_mean", "list")
  validate_mean_fun(out)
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
    builtin_id = "lop",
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
  if (length(mean$npar) != 1L || !is.finite(mean$npar) || mean$npar < 1L ||
      mean$npar != as.integer(mean$npar)) {
    stop("mean$npar must be one positive integer.", call. = FALSE)
  }
  if (!is.character(mean$par_names) || anyNA(mean$par_names) ||
      any(!nzchar(mean$par_names)) || anyDuplicated(mean$par_names)) {
    stop("mean$par_names must contain unique, non-empty names.", call. = FALSE)
  }
  function_fields <- c("mu", "jac", "init", "clip")
  if (any(!vapply(mean[function_fields], is.function, logical(1)))) {
    stop("mean$mu, mean$jac, mean$init, and mean$clip must be functions.", call. = FALSE)
  }
  mean
}

validate_mean_runtime <- function(mean, pheno, index) {
  checked_mean_start(mean, pheno, index)
  mean
}

checked_mean_start <- function(mean, pheno, index) {
  mean <- validate_mean_fun(mean)
  pheno <- as.matrix(pheno)
  index <- as.numeric(index)
  theta0 <- tryCatch(
    mean$init(pheno, index),
    error = function(e) stop("mean$init failed: ", conditionMessage(e), call. = FALSE)
  )
  if (!is.numeric(theta0) || length(theta0) != mean$npar || any(!is.finite(theta0))) {
    stop("mean$init must return one finite numeric value per mean parameter.", call. = FALSE)
  }
  theta_mat <- matrix(as.numeric(theta0), nrow = 1L,
                      dimnames = list(NULL, mean$par_names))
  theta_mat <- tryCatch(
    mean$clip(theta_mat, index),
    error = function(e) stop("mean$clip failed: ", conditionMessage(e), call. = FALSE)
  )
  if (!is.matrix(theta_mat) || !is.numeric(theta_mat) ||
      !identical(dim(theta_mat), c(1L, mean$npar)) || any(!is.finite(theta_mat))) {
    stop("mean$clip must return a finite numeric matrix with unchanged dimensions.", call. = FALSE)
  }
  theta <- as.numeric(theta_mat[1L, ])
  fitted <- tryCatch(
    mean$mu(theta, index),
    error = function(e) stop("mean$mu failed: ", conditionMessage(e), call. = FALSE)
  )
  if (!is.numeric(fitted) || length(fitted) != length(index) || any(!is.finite(fitted))) {
    stop("mean$mu must return one finite numeric value per index value.", call. = FALSE)
  }
  jacobian <- tryCatch(
    mean$jac(theta, index),
    error = function(e) stop("mean$jac failed: ", conditionMessage(e), call. = FALSE)
  )
  if (!is.matrix(jacobian) || !is.numeric(jacobian) ||
      !identical(dim(jacobian), c(length(index), mean$npar)) ||
      any(!is.finite(jacobian))) {
    stop("mean$jac must return a finite length(index) by mean$npar numeric matrix.", call. = FALSE)
  }
  theta
}

as_mean_fun <- function(mean = mean_logistic()) {
  if (is.character(mean)) {
    mean <- match.arg(mean[1], c("logistic", "gompertz", "lop"))
    if (mean == "gompertz") return(mean_gompertz())
    if (mean == "logistic") return(mean_logistic())
    return(mean_lop())
  }
  if (is_auto_mean(mean)) return(mean)
  validate_mean_fun(mean)
}

resolve_mean_fun <- function(mean, pheno, index) {
  mean <- as_mean_fun(mean)
  if (!is_auto_mean(mean)) return(validate_mean_runtime(mean, pheno, index))

  if (identical(mean$auto_type, "compare")) {
    return(compare_mean_models(pheno, index, candidates = mean$candidates,
                               criterion = mean$criterion)$best_mean)
  }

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
    return(validate_mean_runtime(out, pheno, index))
  }

  stop("Unsupported automatic mean-function type: ", mean$auto_type, call. = FALSE)
}

split_diff_theta <- function(theta) {
  list(env1 = theta[1:3], env2 = theta[4:6])
}

split_joint_index <- function(index) {
  index <- as.numeric(index)
  if (length(index) %% 2L != 0L) {
    stop("A stacked two-environment index must have even length.", call. = FALSE)
  }
  n_time <- length(index) %/% 2L
  env1 <- index[seq_len(n_time)]
  env2 <- index[n_time + seq_len(n_time)]
  scale <- max(1, max(abs(c(env1, env2))))
  if (max(abs(env1 - env2)) > 1e-10 * scale) {
    stop("The first joint-model release requires identical environment time schedules.", call. = FALSE)
  }
  env1
}

make_logistic_joint_mean <- function(init_theta = NULL) {
  base_mean <- mean_logistic()
  par_names <- c(paste0("E1_", base_mean$par_names), paste0("E2_", base_mean$par_names))
  if (is.null(init_theta)) {
    init_theta <- c(A = 1, K = 1, T0 = 0, A = 1, K = 1, T0 = 0)
  }
  init_theta <- as.numeric(init_theta)
  if (length(init_theta) != 6L || any(!is.finite(init_theta))) {
    stop("init_theta for the joint logistic mean must contain six finite values.", call. = FALSE)
  }
  names(init_theta) <- par_names

  out <- list(
    name = "logistic_joint",
    builtin_id = "logistic_joint",
    family = "sigmoid_joint",
    base_family = "logistic",
    base_mean = base_mean,
    npar = 6L,
    par_names = par_names,
    mu = function(theta, index) {
      time <- split_joint_index(index)
      th <- split_diff_theta(theta)
      c(base_mean$mu(th$env1, time), base_mean$mu(th$env2, time))
    },
    jac = function(theta, index) {
      time <- split_joint_index(index)
      th <- split_diff_theta(theta)
      J1 <- base_mean$jac(th$env1, time)
      J2 <- base_mean$jac(th$env2, time)
      out_j <- rbind(cbind(J1, matrix(0, nrow(J1), 3L)),
                     cbind(matrix(0, nrow(J2), 3L), J2))
      colnames(out_j) <- par_names
      out_j
    },
    init = function(pheno, index) init_theta,
    clip = function(theta_mat, index) {
      time <- split_joint_index(index)
      e1 <- base_mean$clip(theta_mat[, 1:3, drop = FALSE], time)
      e2 <- base_mean$clip(theta_mat[, 4:6, drop = FALSE], time)
      out_mat <- cbind(e1, e2)
      colnames(out_mat) <- par_names
      out_mat
    },
    component_mu = function(theta, index) {
      th <- split_diff_theta(theta)
      env1 <- base_mean$mu(th$env1, index)
      env2 <- base_mean$mu(th$env2, index)
      list(env1 = env1, env2 = env2, diff = env2 - env1)
    }
  )
  class(out) <- c("mixfunmap_mean", "list")
  out
}
