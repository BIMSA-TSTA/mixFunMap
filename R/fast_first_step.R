first_step_thin <- function(k, h, nt, p, n_markers) {
  full_size <- 10 * k^2 + 6 * k * h + 4 * nt^2 + 6 * h^2
  n_markers <= max(16L, floor((k - h) / (p + 1L))) ||
    full_size > 512 * 1024^2 / 8
}

fast_first_step_context <- function(fit_null, K, include_intercept, n_markers = Inf) {
  tryCatch({
    if (needs_genetic_factor(fit_null$random_cov, fit_null$random_rho)) return(NULL)
    mean_fun <- fit_null$mean
    joint <- identical(mean_fun$builtin_id, "logistic_joint")
    rc <- fit_null$resid_cov
    if (length(n_markers) != 1L || !is.numeric(n_markers) || is.na(n_markers) ||
        n_markers < 1 || isTRUE(fit_null$fix_tau3) ||
        (!is.null(fit_null$fixed_effect_mask) && !all(fit_null$fixed_effect_mask)) ||
        !(fit_null$random_cov$kind %||% "diagonal") %in% c("diagonal", "unstructured")) {
      return(NULL)
    }
    if (joint) {
      if (!inherits(fit_null, "mixfunmap_joint_fit") ||
          !isTRUE(mean_fun$npar == 6L) || !isTRUE(rc$kind %in% joint_sad_kinds())) {
        return(NULL)
      }
      y <- as.matrix(fit_null$pheno_joint)
      time <- fit_null$t_joint
    } else {
      if (!isTRUE(mean_fun$builtin_id %in% c("logistic", "gompertz")) ||
          !isTRUE(mean_fun$npar == 3L)) return(NULL)
      y <- as.matrix(fit_null$pheno)
      time <- fit_null$t
    }
    n <- ncol(y)
    nt <- nrow(y)
    p <- mean_fun$npar
    k <- n * p
    X0 <- make_Xfix(Q = fit_null$Q, n = n, include_intercept = include_intercept)
    h <- ncol(X0) * p
    if (!n || !nt || !h || nrow(X0) != n || length(time) != nt ||
        !identical(dim(fit_null$theta), c(n, as.integer(p))) ||
        !identical(dim(K), c(n, n)) || any(!is.finite(y)) ||
        any(!is.finite(X0)) || qr(X0)$rank < ncol(X0)) return(NULL)

    budget <- 512 * 1024^2 / 8
    thin <- first_step_thin(k, h, nt, p, n_markers)
    if (thin) {
      fixed_size <- 4 * k^2 + 10 * k * h + 8 * nt^2 + 8 * h^2 + 8 * k * p
      per_marker <- 6 * k * p + 8 * h * p + 4 * (h + p)^2
      block_size <- min(64L, floor((budget - fixed_size) / per_marker))
      if (block_size < 1L) return(NULL)
    }
    jitter <- 1e-10
    if (joint) {
      init <- joint_p3d_var_init(fit_null)
      lo <- rep(as.numeric(fit_null$tau2_lower %||% 1e-6), length.out = p)
      hi <- rep(as.numeric(fit_null$tau2_upper %||% 50), length.out = p)
      if (any(!is.finite(c(lo, hi))) || any(lo <= 0 | hi <= lo)) return(NULL)
      tau2 <- pmin(pmax(init$tau2, lo), hi)
      phi_max <- rc$phi_upper %||% 0.999
      phi <- rc$fixed_phi %||% min(max(init$phi, 1e-4), phi_max)
      if (!is.finite(phi) || phi <= 0 || phi > phi_max) return(NULL)
      gamma <- pmin(pmax(init$gamma, 1e-4), 10)
      Sigma <- make_resid_sigma(phi, gamma, nt, rc, init$resid_rho)
    } else {
      tau2 <- pmin(pmax(as.numeric(fit_null$tau2), fit_null$tau2_lower %||% 1e-6),
                   fit_null$tau2_upper %||% 50)
      Sigma <- batch_residual_sigma(fit_null, nt)
      if (is.null(Sigma)) return(NULL)
    }
    if (length(tau2) != p || any(!is.finite(tau2))) return(NULL)
    ck <- chol(stabilize_kinship(K))
    cr <- chol(Sigma + diag(1e-8, nt))
    Rinv <- chol2inv(cr)
    idx <- lapply(seq_len(p), function(a) seq.int(a, k, by = p))
    Ki <- chol2inv(ck)
    M <- matrix(0, k, k)
    if (identical(fit_null$random_cov$kind, "unstructured")) {
      G <- make_random_param_cov(tau2, fit_null$random_cov, fit_null$random_rho)
      cg <- chol(G)
      Gi <- chol2inv(cg)
      ldG <- 2 * sum(log(diag(cg)))
      for (a in seq_len(p)) for (b in seq_len(p))
        M[idx[[a]], idx[[b]]] <- Ki * Gi[a, b]
    } else {
      ldG <- sum(log(tau2))
      for (a in seq_len(p)) {
        ia <- idx[[a]]
        M[ia, ia] <- Ki * (1 / tau2[a])
      }
    }
    Ki <- NULL
    theta <- mean_fun$clip(fit_null$theta, time)
    blocks <- vector("list", n)
    r <- numeric(k)
    yRy <- 0
    for (i in seq_len(n)) {
      rows <- (i - 1L) * p + seq_len(p)
      J <- mean_fun$jac(theta[i, ], time)
      yi <- y[, i] - mean_fun$mu(theta[i, ], time) + as.numeric(J %*% theta[i, ])
      ry <- Rinv %*% yi
      yRy <- yRy + sum(yi * ry)
      r[rows] <- crossprod(J, ry)
      Wi <- crossprod(J, Rinv %*% J)
      blocks[[i]] <- (Wi + t(Wi)) / 2
      M[rows, rows] <- M[rows, rows] + blocks[[i]]
    }
    chol_solve <- function(R, rhs) backsolve(R, forwardsolve(t(R), rhs))
    logdet <- function(R) 2 * sum(log(diag(R)))
    cm <- chol(M)
    M <- NULL
    logdetV <- n * logdet(cr) + p * logdet(ck) + n * ldG + logdet(cm)
    B <- matrix(0, k, h)
    q <- ncol(X0)
    for (a in seq_len(p)) B[idx[[a]], (a - 1L) * q + seq_len(q)] <- X0
    snp_row <- 1L + as.integer(include_intercept)
    perm <- matrix(0L, nrow = q + 1L, ncol = p)
    perm[snp_row, ] <- h + seq_len(p)
    perm[-snp_row, ] <- seq_len(h)
    if (thin) {
      local_W <- do.call(rbind, blocks)
      WB <- first_step_weighted_columns(local_W, X0, p, by_marker = FALSE)
      z <- as.numeric(backsolve(cm, r, transpose = TRUE))
      HB <- backsolve(cm, WB, transpose = TRUE)
      N <- crossprod(B, WB) - crossprod(HB)
      if (any(diag(N) <= jitter)) return(NULL)
      cn <- chol((N + t(N)) / 2 + diag(jitter, h))
      if (any(diag(cn)^2 <= 1e-10 * diag(N))) return(NULL)
      b_rhs <- crossprod(B, r) - crossprod(HB, z)
      b0 <- as.numeric(chol_solve(cn, b_rhs))
      z0 <- z - as.numeric(HB %*% b0)
      ml0 <- 0.5 * (logdetV + yRy - sum(z^2) - sum(b_rhs * b0))
      if (!is.finite(ml0) || any(!is.finite(z0)) ||
          any(!is.finite(HB)) || any(!is.finite(b0))) return(NULL)
      return(list(
        method = "thin", block_size = block_size, n = n, p = p, k = k, h = h,
        perm = as.vector(perm), jitter = jitter, cm = cm, cn = cn, B = B,
        HB = HB, z = z, z0 = z0, b0 = b0, V0 = chol2inv(cn), ml0 = ml0,
        local_W = local_W, raw_info = vapply(blocks, as.numeric, numeric(p * p)),
        r = matrix(r, p, n)
      ))
    }
    W <- Matrix::bdiag(blocks)
    u <- as.numeric(chol_solve(cm, r))
    U <- chol_solve(cm, as.matrix(W))
    cm <- NULL
    P <- as.matrix(W - W %*% U)
    P <- (P + t(P)) / 2
    score <- r - as.numeric(W %*% u)
    PB <- P %*% B
    N <- crossprod(B, PB)
    if (any(diag(N) <= jitter)) return(NULL)
    cn <- chol((N + t(N)) / 2 + diag(jitter, h))
    if (any(diag(cn)^2 <= 1e-10 * diag(N))) return(NULL)
    b_rhs <- crossprod(B, score)
    b0 <- as.numeric(chol_solve(cn, b_rhs))
    E <- chol_solve(cn, t(PB))
    UB <- U %*% B
    u0 <- u - as.numeric(UB %*% b0)
    ml0 <- 0.5 * (logdetV + yRy - sum(r * u) - sum(b_rhs * b0))
    S <- P - PB %*% E
    P <- NULL
    S <- (S + t(S)) / 2
    score <- score - as.numeric(PB %*% b0)
    L <- U - UB %*% E
    if (!is.finite(ml0) || any(!is.finite(S)) || any(!is.finite(L)) ||
        any(!is.finite(score))) return(NULL)

    list(method = "full", n = n, p = p, k = k, h = h, jitter = jitter,
         perm = as.vector(perm), idx = idx,
         E = E, L = L, S = S, score = matrix(score, p, n),
         raw_diag = vapply(blocks, diag, numeric(p)),
         b0 = b0, u0 = u0, V0 = chol2inv(cn), ml0 = ml0)
  }, error = function(e) NULL)
}

first_step_weighted_columns <- function(local_W, X, p, by_marker = TRUE) {
  m <- ncol(X)
  out <- matrix(0, nrow(local_W), p * m)
  expanded <- X[rep(seq_len(nrow(X)), each = p), , drop = FALSE]
  for (a in seq_len(p)) {
    cols <- if (by_marker) seq.int(a, p * m, by = p) else
      (a - 1L) * m + seq_len(m)
    out[, cols] <- local_W[, a] * expanded
  }
  out
}

fast_first_steps <- function(fit_null, geno, K, include_intercept,
                             context = fast_first_step_context(fit_null, K, include_intercept)) {
  tryCatch({
    st <- context
    if (is.null(st) || ncol(geno) != st$n) return(NULL)
    ans <- vector("list", nrow(geno))
    if (!length(ans)) return(ans)
    p <- st$p
    thin <- identical(st$method, "thin")
    block_size <- if (thin) st$block_size else 64L
    if (8 * length(ans) * (st$k + (st$h + p)^2) > 256 * 1024^2) return(NULL)
    for (start in seq.int(1L, length(ans), by = block_size)) {
      rows <- start:min(length(ans), start + block_size - 1L)
      G <- t(as.matrix(geno[rows, , drop = FALSE]))
      good <- which(colSums(!is.finite(G)) == 0L)
      if (!length(good)) next
      rows <- rows[good]
      G <- G[, good, drop = FALSE]
      m <- ncol(G)
      if (thin) {
        WG <- first_step_weighted_columns(st$local_W, G, p)
        HG <- backsolve(st$cm, WG, transpose = TRUE)
        C <- crossprod(st$B, WG) - crossprod(st$HB, HG)
        WG <- NULL
        adjust <- backsolve(st$cn, backsolve(st$cn, C, transpose = TRUE))
        rhs <- st$r %*% G -
          matrix(crossprod(st$z, HG) + crossprod(st$b0, C), nrow = p)
        info <- st$raw_info %*% (G^2)
        raw <- info[seq.int(1L, p * p, by = p + 1L), , drop = FALSE]
      } else {
        rhs <- st$score %*% G
        raw <- st$raw_diag %*% (G^2)
        info <- array(0, c(p, p, m))
        adjust <- array(0, c(st$h, p, m))
        for (a in seq_len(p)) {
          ia <- st$idx[[a]]
          adjust[, a, ] <- st$E[, ia, drop = FALSE] %*% G
          for (b in seq_len(a)) {
            Sab <- st$S[ia, st$idx[[b]], drop = FALSE]
            info[a, b, ] <- info[b, a, ] <- colSums(G * (Sab %*% G))
          }
        }
      }
      direct <- matrix(0, st$k, m)
      for (j in seq_len(m)) {
        one <- tryCatch({
          X <- make_Xfix(G[, j], fit_null$Q, st$n, include_intercept)
          if (!is_snp_fixed_effect_estimable(X)) next
          if (thin) {
            cols <- (j - 1L) * p + seq_len(p)
            Hj <- HG[, cols, drop = FALSE]
            Ej <- adjust[, cols, drop = FALSE]
            A <- matrix(info[, j], p, p) - crossprod(Hj) -
              crossprod(C[, cols, drop = FALSE], Ej)
            A <- (A + t(A)) / 2
          } else {
            A <- info[, , j]
            Ej <- adjust[, , j]
          }
          if (any(diag(A) <= pmax(st$jitter, 1e-10 * raw[, j]))) next
          ca <- chol(A + diag(st$jitter, p))
          if (any(diag(ca)^2 <= 1e-10 * diag(A))) next
          beta <- as.numeric(backsolve(ca, forwardsolve(t(ca), rhs[, j])))
          H <- rbind(-Ej, diag(p))
          b <- c(st$b0, numeric(p)) + as.numeric(H %*% beta)
          V <- tcrossprod(H %*% chol2inv(ca), H)
          ii <- seq_len(st$h)
          V[ii, ii] <- V[ii, ii] + st$V0
          V <- (V + t(V)) / 2
          ml <- st$ml0 - 0.5 * sum(beta * rhs[, j])
          if (any(!is.finite(b)) || any(!is.finite(V)) || !is.finite(ml)) next
          direct[, j] <- if (thin) {
            st$z0 - as.numeric(Hj %*% beta) + as.numeric(st$HB %*% (Ej %*% beta))
          } else as.numeric(tcrossprod(beta, G[, j]))
          list(b_hat = b[st$perm], Vbeta = V[st$perm, st$perm, drop = FALSE],
               ml_nll = ml, solver = "henderson", ok = TRUE)
        }, error = function(e) NULL)
        if (!is.null(one)) ans[[rows[j]]] <- one
      }
      random <- if (thin) backsolve(st$cm, direct) else st$u0 - st$L %*% direct
      for (j in seq_len(m)) {
        i <- rows[j]
        if (is.null(ans[[i]])) next
        if (all(is.finite(random[, j]))) {
          ans[[i]]$u_hat <- random[, j]
        } else {
          ans[i] <- list(NULL)
        }
      }
    }
    ans
  }, error = function(e) NULL)
}
