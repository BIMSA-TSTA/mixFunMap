.builtin_residuals <- c("iid", "cs", "ar1", "sad1")

residual_module <- function(kind) {
  structure(list(kind = kind, name = kind), class = "mixfunmap_residual")
}

residual_iid <- function() residual_module("iid")
residual_cs <- function() residual_module("cs")
residual_ar1 <- function() residual_module("ar1")
residual_sad1 <- function(fixed_one = FALSE) {
  mod <- residual_module("sad1")
  if (isTRUE(fixed_one)) {
    mod$name <- "sad1_fixed_one"
    mod$fixed_one <- TRUE
  }
  mod
}

residual_custom <- function(name, fun, start, lower, upper) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(trimws(name)) ||
      !is.function(fun)) stop("Supply a non-empty name and a function of (par, time).", call. = FALSE)
  valid <- function(z) is.numeric(z) && is.null(dim(z)) && length(z) == length(start) &&
    length(z) > 0L && all(is.finite(z))
  if (!all(vapply(list(start, lower, upper), valid, logical(1))) ||
      any(lower >= upper) || any(start < lower | start > upper)) {
    stop("Supply equal-length finite start, lower and upper vectors with lower < upper and start in bounds.",
         call. = FALSE)
  }
  labels <- names(start) %||% paste0("par", seq_along(start))
  if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Custom parameter names must be nonempty and unique.", call. = FALSE)
  }
  out <- residual_module("custom")
  out$name <- trimws(name)
  out$fun <- fun
  out$start <- stats::setNames(as.numeric(start), labels)
  out$lower <- stats::setNames(as.numeric(lower), labels)
  out$upper <- stats::setNames(as.numeric(upper), labels)
  out
}

as_residual_module <- function(x) {
  if (inherits(x, "mixfunmap_residual") &&
      isTRUE(x$kind %in% c(.builtin_residuals, "custom"))) return(x)
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    key <- sub("\\(1\\)$", "1", tolower(trimws(x)))
    if (key == "sad1_fixed_one") return(residual_sad1(TRUE))
    if (key %in% .builtin_residuals) return(residual_module(key))
  }
  stop("Unknown residual structure. Use iid, cs, ar1, sad1 or residual_custom().",
       call. = FALSE)
}

residual_candidates <- function(candidates) {
  if (missing(candidates) || is.null(candidates) || !length(candidates)) {
    stop("Specify candidates, e.g. c('sad1', 'ar1').", call. = FALSE)
  }
  if (inherits(candidates, "mixfunmap_residual")) candidates <- list(candidates)
  if (is.character(candidates)) candidates <- as.list(candidates)
  if (!is.list(candidates)) stop("Supply residual names or a list of modules.", call. = FALSE)
  mods <- lapply(candidates, as_residual_module)
  labels <- vapply(mods, function(x) x$name, character(1))
  supplied <- names(candidates)
  if (!is.null(supplied)) {
    keep <- !is.na(supplied) & nzchar(supplied)
    labels[keep] <- supplied[keep]
  }
  if (anyDuplicated(tolower(labels))) stop("Use distinct residual candidate names.", call. = FALSE)
  stats::setNames(mods, labels)
}

residual_auto <- function(candidates, criterion = c("BIC", "AIC")) {
  structure(list(candidates = residual_candidates(candidates), criterion = match.arg(criterion)),
            class = "mixfunmap_residual_auto")
}

is_extended_residual <- function(resid_cov) {
  isTRUE(resid_cov$kind %in% c("iid", "cs", "ar1", "custom", "joint_time"))
}

residual_start_variance <- function(y) {
  v <- mean((y - rowMeans(y))^2) / 2
  min(50, max(1e-7, v))
}

prepare_residual <- function(mod, index, y) {
  mod <- as_residual_module(mod)
  if (isTRUE(mod$fixed_one)) stop("Fixed phi = 1 is a joint-model option.", call. = FALSE)
  mod$time <- as.numeric(index)
  nt <- length(index)
  if (nt < 2L) stop("At least two visits are required.", call. = FALSE)
  if (mod$kind == "custom") return(mod)
  mod$start <- c(log_variance = log(residual_start_variance(y)))
  mod$lower <- c(log_variance = log(1e-8))
  mod$upper <- c(log_variance = log(100))
  if (mod$kind != "iid") {
    lo <- switch(mod$kind, cs = -1 / (nt - 1) + 1e-6, ar1 = -0.9999, sad1 = 1e-4)
    hi <- if (mod$kind == "sad1") 0.98 else 0.9999
    nm <- if (mod$kind == "sad1") "phi" else "rho"
    mod$start[nm] <- 0.5
    mod$lower[nm] <- lo
    mod$upper[nm] <- hi
  }
  if (mod$kind == "ar1") mod$lag <- abs(outer(seq_len(nt), seq_len(nt), "-"))
  mod
}

residual_decode <- function(spec, par) {
  par <- stats::setNames(as.numeric(par), names(spec$start))
  if (spec$kind == "custom") return(par)
  if (spec$kind == "joint_time") return(joint_residual_decode(spec, par))
  out <- c(variance = exp(par[[1L]]))
  if (spec$kind == "sad1") names(out) <- "innovation_variance"
  if (length(par) > 1L) out <- c(out, par[2L])
  out
}

residual_time_factor <- function(spec, rho) {
  nt <- length(spec$time)
  switch(spec$kind,
    iid = diag(nt),
    cs = (1 - rho) * diag(nt) + rho,
    ar1 = rho^spec$lag,
    sad1 = sad1_base(rho, nt, phi_upper = spec$phi_upper %||% 0.98),
    stop("Unsupported time covariance.", call. = FALSE)
  )
}

residual_matrix <- function(spec, par) {
  if (!is.numeric(par) || length(par) != length(spec$start) || any(!is.finite(par))) {
    stop("Invalid residual parameter vector.", call. = FALSE)
  }
  if (spec$kind == "joint_time") return(joint_residual_matrix(spec, par))
  if (spec$kind != "custom") return(exp(par[[1L]]) * residual_time_factor(spec, par[2L]))
  mat <- spec$fun(residual_decode(spec, par), spec$time)
  nt <- length(spec$time)
  if (!is.matrix(mat) || !is.numeric(mat) || !identical(dim(mat), c(nt, nt)) ||
      any(!is.finite(mat)) || !isSymmetric(unname(mat), tol = 1e-10)) {
    stop("Custom residual covariance must be a finite symmetric time-by-time numeric matrix.",
         call. = FALSE)
  }
  mat <- (mat + t(mat)) / 2
  tryCatch(chol(mat), error = function(e) {
    stop("Custom residual covariance must be positive definite.", call. = FALSE)
  })
  mat
}
