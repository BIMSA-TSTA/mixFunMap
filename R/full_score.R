make_full_score <- function(ytil, Xstar, Zstar, n, n_time, p, resid_cov,
                            random_cov, context) {
  stopifnot(identical(random_cov$kind,"unstructured"), isTRUE(context$ok))
  x <- as.matrix(Xstar)
  y <- as.numeric(ytil)
  j <- as.matrix(Zstar %*% diag(p)[rep(seq_len(p), n), , drop = FALSE])
  joint <- (resid_cov$kind %||% "sad1") %in% joint_sad_kinds()
  nt <- if (joint) n_time %/% 2L else n_time
  lag <- outer(seq_len(nt), seq_len(nt), "-")
  prev <- NULL
  result <- NULL
  function(par) {
    if (identical(prev, par)) return(result)
    v <- parse_var_vec(par, p, resid_cov, random_cov)
    L <- full_genetic_factor(v$tau2, random_cov, v$random_rho)
    S <- make_resid_sigma(v$phi, v$gamma, n_time, resid_cov, v$resid_rho)
    out <- full_reml_score_cpp(y, x, j, context$Kinv, context$logdetK, L, S)
    dR <- 0.5 * (out$dR + t(out$dR))
    scale <- tcrossprod(v$gamma)
    if (length(v$resid_rho))
      scale[1, 2] <- scale[2, 1] <- scale[1, 2] * v$resid_rho
    dphi <- drho <- numeric()
    if (is.null(resid_cov$fixed_phi)) {
      H <- v$phi^pmax(lag,0)
      H[lag < 0] <- 0
      dH <- (1 - v$phi) * lag * H
      V <- tcrossprod(dH, H)
      dphi <- sum(dR * kronecker(scale, V + t(V)))
    }
    dgamma <- 2 * colSums(matrix(rowSums(dR * S), nt))
    if (length(v$resid_rho)) {
      ix <- seq_len(nt)
      drho <- 2 * sum(dR[ix,ix+nt] * S[ix,ix]) *
        v$gamma[2] / v$gamma[1] * (1-v$resid_rho^2)
    }
    products <- out$dL * L
    dtau <- rowSums(products) / 2
    dz <- numeric(length(v$random_rho))
    pos <- 0L
    for (i in 2:p) {
      scale_i <- sqrt(v$tau2[i])
      for (l in seq_len(i-1L)) {
        pos <- pos + 1L
        r <- v$random_rho[pos]
        dz[pos] <- out$dL[i,l] * scale_i * (1-r*r) -
          r * sum(products[i, (l+1L):i])
        scale_i <- scale_i * sqrt((1-r)*(1+r))
      }
    }
    penalty <- random_cov$logdet_penalty %||% 0
    if (penalty > 0) {
      out$value <- out$value - penalty * sum(log1p(-v$random_rho^2))
      dz <- dz + 2 * penalty * v$random_rho
    }
    grad <- c(dphi, dgamma, dtau, drho, dz)
    if (length(grad) != length(par) || !all(is.finite(grad)))
      stop("Invalid dimension or non-finite unstructured REML score.", call. = FALSE)
    prev <<- par
    result <<- list(value = out$value, gradient = grad)
    result
  }
}

full_score_controls <- function(n, n_time, p, v0, resid_cov, random_cov, maxit) {
  pars <- parse_var_vec(v0, p, resid_cov, random_cov)
  high <- c(pars$tau_start + seq_len(p) - 1L,
            length(v0) + seq_len(length(pars$random_rho)) - length(pars$random_rho))
  sc <- rep(1, length(v0))
  sc[high] <- sqrt(max(1, n_time/2))
  list(maxit = maxit, fnscale = n * n_time, parscale = sc, factr = 1e5, lmm = 15L)
}
