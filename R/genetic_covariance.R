joint_stopping_ambiguous <- function(margins, kind,
             joint_fast = identical(Sys.getenv("MIXFUNMAP_EIGEN_JOINT"), "1")) {
  near <- any(is.finite(margins) & abs(margins) <= 1e-9)
  if (!near || !joint_fast || !identical(kind, "logistic_joint")) return(near)
  !any(is.finite(margins) & margins > 1e-8)
}

genetic_structure <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x) ||
      !x %in% c("diagonal", "unstructured", "full"))
    stop("kinship_cov must be 'diagonal' or 'unstructured'.", call. = FALSE)
  if (x == "full") "unstructured" else x
}

full_genetic_spec <- function(p) {
  if (length(p) != 1L || !is.finite(p) || p < 2L || p != as.integer(p))
    stop("An unstructured genetic covariance requires at least two parameters.",
         call. = FALSE)
  list(kind = "unstructured", npar = as.integer(p), rho_upper = 0.999)
}

full_genetic_factor <- function(tau2, spec, z = NULL) {
  p <- length(tau2)
  if (!isTRUE(spec$npar == p) || p < 2L)
    stop("Unstructured covariance dimension does not match tau2.", call. = FALSE)
  nz <- p * (p - 1L) / 2L
  if (is.null(z)) z <- numeric(nz)
  if (!is.numeric(z) || length(z) != nz || any(!is.finite(z)) || any(abs(z) >= 1))
    stop("Supply p*(p-1)/2 finite genetic partial correlations in (-1,1).",
         call. = FALSE)
  L <- diag(p)
  pos <- 0L
  for (i in 2:p) {
    j <- seq_len(i-1L)
    row <- z[pos + j]
    s <- cumprod(c(1, sqrt((1 - row) * (1 + row))))
    L[i, j] <- row * s[j]
    L[i, i] <- s[i]
    pos <- pos + i - 1L
  }
  sqrt(tau2) * L
}

full_genetic_matrix <- function(tau2, spec, z = NULL) {
  G <- tcrossprod(full_genetic_factor(tau2, spec, z))
  diag(G) <- tau2
  G
}

needs_genetic_factor <- function(spec, z) {
  if (!identical(spec$kind, "unstructured") || !length(z)) return(FALSE)
  L <- full_genetic_factor(rep(1, spec$npar), spec, z)
  isTRUE(rcond(tcrossprod(L)) < 1e-4)
}

decorate_genetic_fit <- function(fit) {
  if (!identical(fit$random_cov$kind, "unstructured") || !isTRUE(fit$usable))
    return(fit)
  p <- length(fit$tau2)
  G <- make_random_param_cov(fit$tau2, fit$random_cov, fit$random_rho)
  dimnames(G) <- list(fit$mean$par_names, fit$mean$par_names)
  R <- stats::cov2cor(G)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 0 || any(!is.finite(ev)))
    stop("Numerically singular fitted genetic correlation matrix.", call. = FALSE)
  fit$kinship_cov <- "unstructured"
  fit$genetic_covariance <- G
  fit$genetic_correlation <- R
  fit$genetic_diagnostics <- list(
    dimension = p, n_genetic_parameters = as.integer(p * (p+1L) / 2L),
    min_correlation_eigenvalue = min(ev),
    correlation_condition = max(ev) / min(ev),
    max_abs_correlation = max(abs(R[lower.tri(R)])),
    partial_boundary = any(abs(fit$random_rho) >= fit$random_cov$rho_upper * (1-1e-4)),
    variance_boundary = any(fit$tau2 <= fit$tau2_lower * (1+1e-4) |
                            fit$tau2 >= fit$tau2_upper * (1-1e-4))
  )
  fit
}
