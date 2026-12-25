prepare_p3d_scan <- function(fit, test = c("wald", "p3d_lrt")) {
  test <- match.arg(test)
  if (inherits(fit, "mixfunmap_joint_fit") || !isTRUE(fit$usable) ||
      is.null(fit$pheno) || is.null(fit$K) || is.null(fit$t) || is.null(fit$Xfix))
    stop("A usable single-environment null fit with aligned data is required.")
  fit$geno <- NULL
  mode <- fit$optimization %||% "auto"
  solver <- fit$solver %||% "henderson"
  K <- stabilize_kinship(fit$K)
  cache <- new_scan_cache(mode, solver, K)
  prime_scan_cache(cache)
  refreshes <- 0L
  if (identical(test, "p3d_lrt")) {
    fit <- refresh_p3d_linearized_fit(fit, as.matrix(fit$pheno), fit$t, fit$Xfix,
                                     K, mean_fun = fit$mean, cache = cache$refresh)
    if (!isTRUE(fit$p3d_likelihood_refreshed))
      stop("The null P3D profile likelihood could not be evaluated.")
    refreshes <- 1L
  }
  state <- list(cache = cache)
  run <- function(geno, max_outer_snp = 6L, tol_theta = 0.1) {
    if (!is.null(fit$sample_ids)) {
      geno <- align_genotype_to_fit(geno, fit)
    } else if (!identical(colnames(geno), colnames(fit$pheno))) {
      stop("Marker sample order differs from the null fit.")
    }
    out <- scan_snp_QK(
      snp_mat = geno, pheno = fit$pheno, t = fit$t, Q = fit$Q, K = K,
      cores = 1L, fit_null = fit, max_outer_snp = max_outer_snp,
      tol_theta = tol_theta, test = test,
      include_intercept = isTRUE(fit$include_intercept),
      damp_alpha = fit$damp_alpha %||% 0.2, fix_tau3 = fit$fix_tau3 %||% FALSE,
      solver = solver, mean = fit$mean %||% mean_logistic(),
      optimization = mode, .prepared = state
    )
    out$sample_ids <- fit$sample_ids
    out$sample_audit <- fit$sample_audit
    out$input_orientation <- fit$input_orientation
    out
  }
  attr(run, "null_refreshes") <- refreshes
  run
}
