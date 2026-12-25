residual_fast_context <- function(Y, B, X, K, tau2_lower = 1e-6, tau2_upper = 50) {
  n <- ncol(Y)
  nt <- nrow(Y)
  p <- ncol(B)
  q <- ncol(X)
  if (nrow(B) != nt || nrow(X) != n || nrow(K) != n || ncol(K) != n ||
      p < 1L || q < 1L || p >= nt || q >= n) {
    stop("Need compatible Y, B, X and K with more visits and samples than basis and fixed-effect columns, respectively.",
         call. = FALSE)
  }
  qrB <- qr(B)
  qrX <- qr(X)
  if (qrB$rank != p || qrX$rank != q) {
    stop("The common curve Jacobian and fixed-effect design must have full column rank.",
         call. = FALSE)
  }
  lo <- rep(as.numeric(tau2_lower), length.out = p)
  hi <- rep(as.numeric(tau2_upper), length.out = p)
  if (any(!is.finite(c(lo, hi))) || any(lo <= 0 | hi <= lo)) {
    stop("tau2 bounds must be finite, positive, and ordered.", call. = FALSE)
  }

  U <- qr.Q(qrX, complete = TRUE)
  P <- U[, -seq_len(q), drop = FALSE]
  H <- qr.Q(qrB, complete = TRUE)[, -seq_len(p), drop = FALSE]
  eig <- eigen(crossprod(P, K %*% P), symmetric = TRUE)
  if (min(eig$values) < -1e-10 * max(1, abs(eig$values))) {
    stop("K is not positive semidefinite on the fixed-effect contrasts.", call. = FALSE)
  }
  offset <- (nt * n - p * q) * log(2 * pi) +
    2 * p * sum(log(abs(diag(qr.R(qrX))))) +
    2 * q * sum(log(abs(diag(qr.R(qrB)))))
  scale2 <- mean((Y - rowMeans(Y))^2)
  tau2 <- pmin(hi, pmax(lo, scale2 * nt / (p * colSums(B^2))))
  list(B = B, H = H, lambda = pmax(0, eig$values), offset = offset,
       Yp = Y %*% P %*% eig$vectors,
       Yq = crossprod(H, Y %*% U[, seq_len(q), drop = FALSE]),
       n = n, nt = nt, p = p, q = q, tau2 = tau2,
       tau2_lower = lo, tau2_upper = hi)
}

residual_fast_eval <- function(ctx, R, tau2, gradient = FALSE) {
  U <- chol(R)
  C <- chol(crossprod(ctx$H, R %*% ctx$H))
  Yw <- forwardsolve(t(U), ctx$Yp)
  Bw <- forwardsolve(t(U), ctx$B)
  Yh <- forwardsolve(t(C), ctx$Yq)
  s <- svd(t(t(Bw) * sqrt(tau2)), nv = if (gradient) ctx$p else 0L)
  Z <- crossprod(s$u, Yw)
  G <- 1 + tcrossprod(s$d^2, ctx$lambda)
  perp <- Yw - s$u %*% Z
  rss <- sum(Yh^2) + sum(perp^2) + sum(Z^2 / G)
  logdet <- 2 * ((ctx$n - ctx$q) * sum(log(diag(U))) +
                   ctx$q * sum(log(diag(C)))) + sum(log(G))
  value <- 0.5 * (ctx$offset + logdet + rss)
  if (!is.finite(value)) stop("Non-finite REML objective.", call. = FALSE)
  if (!gradient) return(value)

  shrink <- rowSums(1 - 1 / G)
  latent <- s$v %*% (s$d * (Z / G))
  dtau <- 0.5 * drop(s$v^2 %*% shrink - latent^2 %*% ctx$lambda)
  a <- perp + s$u %*% (Z / G)
  iU <- backsolve(U, diag(ctx$nt))
  iC <- ctx$H %*% backsolve(C, diag(nrow(C)))
  dR <- 0.5 * ((ctx$n - ctx$q) * tcrossprod(iU) -
                 tcrossprod(iU %*% s$u %*% diag(shrink^0.5, nrow = ctx$p)) -
                 tcrossprod(iU %*% a) + ctx$q * tcrossprod(iC) -
                 tcrossprod(iC %*% Yh))
  list(value = value, dtau = dtau, dR = dR)
}

residual_fast_nll <- function(ctx, spec, par, tau2) {
  residual_fast_eval(ctx, residual_matrix(spec, par), tau2)
}

residual_fast_score <- function(spec, par, R, dR) {
  out <- numeric(length(par))
  for (j in seq_along(par)) {
    if (j == 1L && spec$kind %in% .builtin_residuals) {
      out[j] <- sum(dR * R)
      next
    }
    step <- .Machine$double.eps^(1 / 3) * max(abs(par[j]), abs(spec$start[j]), 1e-4)
    lo <- hi <- par
    lo[j] <- max(spec$lower[j], par[j] - step)
    hi[j] <- min(spec$upper[j], par[j] + step)
    left <- if (lo[j] == par[j]) R else
      tryCatch(residual_matrix(spec, lo), error = function(e) NULL)
    right <- if (hi[j] == par[j]) R else
      tryCatch(residual_matrix(spec, hi), error = function(e) NULL)
    if (is.null(left)) {
      lo[j] <- par[j]
      left <- R
    }
    if (is.null(right)) {
      hi[j] <- par[j]
      right <- R
    }
    if (hi[j] <= lo[j]) stop("Cannot differentiate the residual covariance.",
                              call. = FALSE)
    out[j] <- sum(dR * (right - left)) / (hi[j] - lo[j])
  }
  out
}

residual_fast_fit <- function(ctx, spec) {
  p <- seq_len(ctx$p)
  r <- ctx$p + seq_along(spec$start)
  scale <- rep(1, length(spec$start))
  if (spec$kind == "custom" || identical(spec$temporal$kind, "custom")) {
    i <- spec$start != 0
    scale[i] <- abs(spec$start[i])
  }
  lower <- c(log(ctx$tau2_lower), spec$lower / scale)
  upper <- c(log(ctx$tau2_upper), spec$upper / scale)
  init <- c(log(ctx$tau2), spec$start / scale)
  decode <- function(x) {
    par <- pmin(spec$upper, pmax(spec$lower, x[r] * scale))
    stats::setNames(par, names(spec$start))
  }
  residual_matrix(spec, spec$start)
  last_x <- last_eval <- NULL
  objective <- function(x) {
    if (!identical(last_x, x)) {
      par <- decode(x)
      ev <- tryCatch({
        R <- residual_matrix(spec, par)
        ans <- residual_fast_eval(ctx, R, exp(x[p]), gradient = TRUE)
        ans$R <- R
        ans
      }, error = function(e) NULL)
      last_x <<- x
      last_eval <<- ev
    }
    if (is.null(last_eval)) 1e50 else last_eval$value
  }
  gradient <- function(x) {
    objective(x)
    if (is.null(last_eval)) return(rep(0, length(x)))
    g <- residual_fast_score(spec, decode(x), last_eval$R, last_eval$dR)
    c(last_eval$dtau, g * scale)
  }
  alternate <- init
  alternate[p] <- pmax(lower[p], init[p] - log(5))
  if (spec$kind %in% .builtin_residuals) {
    alternate[r[1]] <- min(upper[r[1]], init[r[1]] + log(2))
    if (length(r) > 1L) alternate[r[2]] <- min(upper[r[2]], 0.82)
  } else if (spec$kind == "joint_time") {
    if (!identical(spec$temporal$kind, "custom")) {
      j <- r[1:2]
      alternate[j] <- pmin(upper[j], init[j] + log(2))
      if (length(spec$shape) == 1L) {
        alternate[r[spec$shape]] <- if (spec$temporal$kind == "ar1") atanh(0.82) else 0.82
      }
    }
  }
  starts <- list(init, alternate)
  tries <- lapply(starts, function(x) {
    tryCatch(stats::nlminb(x, objective, gradient = gradient, lower = lower,
                           upper = upper, control = list(rel.tol = 1e-10,
                                                        eval.max = 500L)),
             error = function(e) list(convergence = 1L, objective = Inf,
                                     message = conditionMessage(e)))
  })
  values <- vapply(tries, function(z) z$objective, numeric(1))
  ok <- vapply(tries, function(z) z$convergence == 0L, logical(1)) &
    is.finite(values) & values < 1e50
  if (!any(ok) || min(values) < min(values[ok]) - 1e-6) {
    start <- tries[[which.min(values)]]$par %||% init
    fallback <- tryCatch(
      stats::optim(start, objective, gradient, method = "L-BFGS-B",
                   lower = lower, upper = upper, control = list(factr = 1e5)),
      error = function(e) NULL
    )
    if (!is.null(fallback) && fallback$convergence == 0L &&
        is.finite(fallback$value) && fallback$value < 1e50) {
      tries[[3L]] <- fallback
      values <- c(values, fallback$value)
      ok <- c(ok, TRUE)
    }
  }
  if (!any(ok)) {
    why <- unique(vapply(tries, function(z) z$message %||% "failed", character(1)))
    stop("REML optimization failed. ", paste(why, collapse = " | "), call. = FALSE)
  }
  best <- which(ok)[which.min(values[ok])]
  x <- tries[[best]]$par
  par <- decode(x)
  tau2 <- exp(x[p])
  terms <- colnames(ctx$B) %||% seq_len(ctx$p)
  labels <- c(paste0("tau2_", terms), names(spec$start))
  eps <- 1e-6 * pmax(1, abs(x))
  hit <- (x - lower <= eps) | (upper - x <= eps)
  list(logLik = -residual_fast_nll(ctx, spec, par, tau2), par = par, tau2 = tau2,
       converged = TRUE, reason = NA_character_, at_boundary = any(hit),
       boundary = labels[hit], attempts = length(tries))
}
