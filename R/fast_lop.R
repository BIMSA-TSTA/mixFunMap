fast_lop_scan <- function(fit_null, geno, K, max_outer_snp, tol_theta,
                          damp_alpha, include_intercept, cache = NULL) {
  tryCatch({
    mf <- fit_null$mean
    if (!identical(mf$builtin_id %||% mf$family, "lop") ||
        !(fit_null$random_cov$kind %||% "diagonal") %in% c("diagonal", "unstructured") ||
        isTRUE(fit_null$fix_tau3) ||
        (!is.null(fit_null$fixed_effect_mask) && !all(fit_null$fixed_effect_mask))) {
      return(NULL)
    }
    if (length(max_outer_snp) != 1L || !is.finite(max_outer_snp) ||
        max_outer_snp < 1L || max_outer_snp != as.integer(max_outer_snp) ||
        length(damp_alpha) != 1L || !is.finite(damp_alpha) ||
        damp_alpha <= 0 || damp_alpha > 1 ||
        length(tol_theta) != 1L || !is.finite(tol_theta) || tol_theta <= 0) {
      return(NULL)
    }

    n <- ncol(geno)
    m <- nrow(geno)
    nt <- nrow(fit_null$pheno)
    p <- as.integer(mf$npar)
    theta0 <- fit_null$theta
    if (!is.numeric(geno) || m < 1L || nt < p || p < 1L ||
        ncol(fit_null$pheno) != n || length(fit_null$t) != nt ||
        !identical(dim(theta0), c(n, p)) || any(!is.finite(theta0)) ||
        length(fit_null$tau2) != p || any(!is.finite(fit_null$tau2)) ||
        length(fit_null$phi) != 1L || length(fit_null$gamma) != 1L ||
        !identical(mf$par_names, paste0("L", seq_len(p) - 1L))) return(NULL)

    X0 <- make_Xfix(Q = fit_null$Q, n = n, include_intercept = include_intercept)
    q <- ncol(X0)
    h <- p * q
    if (nrow(X0) != n || q < 1L || q >= n || "SNP" %in% colnames(X0) ||
        qr(X0, tol = 1e-7)$rank != q) return(NULL)
    key <- list(include_intercept, getOption("matprod"))
    if (isTRUE(getOption("mixFunMap.reuse", TRUE)) && same_inputs(key, cache$lop$key)) {
      ctx <- cache$lop$value
      .reuse_state$last_scan$lop_hit <- TRUE
    } else {
      ctx <- lop_setup(fit_null, K, mf, X0, n, nt, p, h)
      if (is.null(ctx)) return(NULL)
      if (!is.null(cache) && isTRUE(getOption("mixFunMap.reuse", TRUE)) &&
          as.numeric(utils::object.size(ctx)) <= 64 * 1024^2)
        cache$lop <- list(key = key, value = ctx)
      .reuse_state$last_scan$lop_hit <- FALSE
    }
    U <- ctx$U
    lambda <- ctx$lambda
    tau2 <- ctx$tau2
    X <- ctx$X
    Ip <- ctx$Ip
    ridge <- ctx$ridge
    H <- ctx$H
    F <- ctx$F
    z <- ctx$z
    CA <- ctx$CA
    tb <- ctx$tb
    base_quad <- ctx$base_quad
    logdet <- ctx$logdet
    null_ml <- fit_null$ml_nll %||% NA_real_
    out <- matrix(NA_real_, m, p + 7L, dimnames = list(
      rownames(geno),
      c(paste0("beta", mf$par_names), paste0("wald", p, "df"),
        paste0("lrt", p, "df"), "wald_pval", "lrt_pval", "pval",
        "converged", "outer_converged")
    ))

    step_scale <- damp_alpha * (1 - damp_alpha)^(max_outer_snp - 1L)
    theta_scale <- max(1, abs(theta0))
    block <- max(1L, min(256L, floor(2e6 / (n * p + h * p + p * p))))
    for (start in seq.int(1L, m, by = block)) {
      rows <- start:min(start + block - 1L, m)
      valid <- vapply(rows, function(i) {
        is_snp_fixed_effect_estimable(cbind(X0, SNP = as.numeric(geno[i, ])))
      }, logical(1))
      rows <- rows[valid]
      if (!length(rows)) next
      G <- crossprod(U, t(geno[rows, , drop = FALSE]))
      M <- crossprod(H, G^2)
      L <- forwardsolve(t(CA), matrix(crossprod(F, G), nrow = h))
      score <- crossprod(z, G) - matrix(crossprod(tb, L), nrow = p)
      nm <- length(rows)
      beta <- matrix(0, p, nm)
      rhs <- matrix(0, h, nm)
      ok <- rep(FALSE, nm)
      for (j in seq_len(nm)) {
        cols <- (j - 1L) * p + seq_len(p)
        Lj <- L[, cols, drop = FALSE]
        S <- matrix(M[, j], p, p) + ridge * Ip - crossprod(Lj)
        cs <- tryCatch(chol(S), error = function(e) NULL)
        if (is.null(cs) || !all(is.finite(cs)) ||
            min(diag(cs))^2 < 1e-10 * max(abs(M[, j])) ||
            rcond(S) < 1e-11) next
        beta[, j] <- backsolve(cs, forwardsolve(t(cs), score[, j]))
        rhs[, j] <- tb - Lj %*% beta[, j]
        ok[j] <- TRUE
      }
      if (!any(ok)) next

      nuisance <- backsolve(CA, rhs)
      fixed <- vector("list", p)
      for (k in seq_len(p)) {
        pos <- (k - 1L) * q + seq_len(q)
        fixed[[k]] <- X %*% nuisance[pos, , drop = FALSE] +
          sweep(G, 2L, beta[k, ], "*")
      }
      distance <- numeric(nm)
      Rz <- vector("list", p)
      for (k in seq_len(p)) {
        resid <- matrix(z[, k], n, nm)
        for (l in seq_len(p)) {
          resid <- resid - H[, k + (l - 1L) * p] * fixed[[l]]
        }
        Rz[[k]] <- resid
      }
      for (k in seq_len(p)) {
        if (is.null(ctx$Gpar)) {
          shift <- (lambda * tau2[k]) * Rz[[k]]
        } else {
          shift <- 0
          for (l in seq_len(p)) shift <- shift + ctx$Gpar[k, l] * Rz[[l]]
          shift <- lambda * shift
        }
        target <- U %*% (fixed[[k]] + shift)
        distance <- pmax(distance, apply(abs(target - theta0[, k]), 2L, max))
      }
      step <- step_scale * distance
      ok <- ok & is.finite(step) &
        abs(step - tol_theta) > 1e-9 * pmax(theta_scale, distance)
      wald <- colSums(score * beta)
      alt_ml <- 0.5 * (logdet + base_quad - wald)
      ok <- ok & is.finite(wald) & wald >= 0 & is.finite(alt_ml)
      if (!any(ok)) next
      lrt <- if (is.finite(null_ml)) pmax(0, 2 * (null_ml - alt_ml)) else
        rep(NA_real_, nm)
      pw <- stats::pchisq(wald, df = p, lower.tail = FALSE)
      pl <- stats::pchisq(lrt, df = p, lower.tail = FALSE)
      out[rows[ok], ] <- cbind(t(beta), wald, lrt, pw, pl, pw, 1,
                               as.numeric(step < tol_theta))[ok, , drop = FALSE]
    }
    out
  }, error = function(e) NULL)
}

lop_setup <- function(fit_null, K, mf, X0, n, nt, p, h) {
  B <- lop_basis(fit_null$t, mf$degree, mf$scale_index %||% TRUE)
  if (ncol(B) != p || qr(B)$rank != p) return(NULL)

  eig <- eigen(stabilize_kinship(K), symmetric = TRUE)
  lambda <- eig$values
  U <- eig$vectors
  if (length(lambda) != n || min(lambda) <= 0 ||
      min(lambda) <= 1e-12 * max(lambda)) return(NULL)
  tau2 <- pmin(pmax(fit_null$tau2, fit_null$tau2_lower %||% 1e-6),
               fit_null$tau2_upper %||% 50)
  R <- batch_residual_sigma(fit_null, nt)
  if (is.null(R)) return(NULL)
  R <- R + diag(1e-8, nt)
  Gpar <- if (identical(fit_null$random_cov$kind, "unstructured"))
    make_random_param_cov(tau2, fit_null$random_cov, fit_null$random_rho)
  BG <- B %*% (Gpar %||% diag(tau2, nrow = p, ncol = p)) %*% t(B)
  X <- crossprod(U, X0)
  Y <- fit_null$pheno %*% U
  Ip <- diag(p)
  ridge <- 1e-10

  A <- diag(ridge, h)
  b <- numeric(h)
  H <- matrix(0, n, p * p)
  F <- matrix(0, n, h * p)
  z <- matrix(0, n, p)
  logdet <- yy <- 0
  for (i in seq_len(n)) {
    C <- chol(R + lambda[i] * BG)
    whitened <- forwardsolve(t(C), cbind(B, Y[, i]))
    WB <- whitened[, seq_len(p), drop = FALSE]
    wy <- whitened[, p + 1L]
    W <- crossprod(WB)
    zi <- crossprod(WB, wy)
    D <- kronecker(Ip, matrix(X[i, ], nrow = 1L))
    Fi <- crossprod(D, W)
    A <- A + Fi %*% D
    b <- b + crossprod(D, zi)
    H[i, ] <- as.vector(W)
    F[i, ] <- as.vector(Fi)
    z[i, ] <- zi
    logdet <- logdet + 2 * sum(log(diag(C)))
    yy <- yy + sum(wy^2)
  }
  if (!is.finite(yy) || !is.finite(logdet) || rcond(A) < 1e-11) return(NULL)
  CA <- chol(A)
  tb <- forwardsolve(t(CA), b)
  base_quad <- yy - sum(tb^2)
  list(U=U, lambda=lambda, tau2=tau2, Gpar=Gpar, X=X, Ip=Ip, ridge=ridge,
       H=H, F=F, z=z, CA=CA, tb=tb, base_quad=base_quad, logdet=logdet)
}
