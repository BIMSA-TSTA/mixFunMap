residual_working_curve <- function(y, index, mean, include_intercept) {
  if (mean$npar >= nrow(y)) stop("Need more visits than curve parameters.", call. = FALSE)
  if (identical(mean$builtin_id, "lop")) {
    B <- mean$jac(rep(0, mean$npar), index)
    return(list(Y = y, B = B, approximate = FALSE, theta = NULL))
  }
  mu <- rowMeans(y)
  ref <- screen_one_mean(mean, y, index, mu, max(abs(mu), 1e-12))
  B <- mean$jac(ref$theta, index)
  colnames(B) <- mean$par_names
  working <- y - ref$fitted
  if (!include_intercept) working <- working + drop(B %*% ref$theta)
  list(Y = working, B = B, approximate = TRUE, theta = ref$theta)
}

rank_residual_models <- function(ctx, modules, specs, criterion, aligned, approximate, reference) {
  labels <- names(modules)
  tab <- data.frame(model = labels, df = NA_integer_, logLik = NA_real_,
                    converged = FALSE, reason = NA_character_, at_boundary = NA,
                    boundary = NA_character_, attempts = NA_integer_,
                    row.names = NULL, stringsAsFactors = FALSE)
  parameters <- tau2 <- stats::setNames(vector("list", length(labels)), labels)
  for (i in seq_along(specs)) {
    spec <- specs[[i]]
    tab$df[i] <- ctx$p + length(spec$start)
    ans <- tryCatch(residual_fast_fit(ctx, spec), error = identity)
    if (inherits(ans, "error")) {
      tab$reason[i] <- conditionMessage(ans)
      next
    }
    parameters[[i]] <- residual_decode(spec, ans$par)
    tau2[[i]] <- stats::setNames(as.numeric(ans$tau2), colnames(ctx$B))
    tab$logLik[i] <- ans$logLik
    tab$converged[i] <- ans$converged
    tab$at_boundary[i] <- ans$at_boundary
    tab$boundary[i] <- paste(ans$boundary, collapse = ", ")
    tab$attempts[i] <- ans$attempts
    modules[[i]]$screen_start <- ans$par
    modules[[i]]$screen_index <- aligned$index
  }
  if (!any(tab$converged)) {
    stop("No residual model converged. ",
         paste(paste0(labels, ": ", tab$reason), collapse = " | "), call. = FALSE)
  }
  tab$AIC <- -2 * tab$logLik + 2 * tab$df
  tab$BIC <- -2 * tab$logLik + log(ctx$n) * tab$df
  score <- tab[[criterion]]
  tab$delta <- score - min(score[tab$converged])
  tab$tied_best <- tab$converged & tab$delta <= 1e-4
  winner <- which(tab$tied_best)[1L]
  tab$selected <- seq_len(nrow(tab)) == winner
  structure(list(best_residual = modules[[winner]], table = tab, criterion = criterion,
                 parameters = parameters, tau2 = tau2, n = ctx$n, index = aligned$index,
                 sample_ids = aligned$sample_ids, sample_audit = aligned$sample_audit,
                 approximate = approximate, reference = reference),
            class = "mixfunmap_residual_comparison")
}

screen_aligned_residuals <- function(aligned, mean, auto, include_intercept,
                                     tau2_lower = 1e-6, tau2_upper = 50) {
  y <- aligned$pheno
  index <- aligned$index
  work <- residual_working_curve(y, index, mean, include_intercept)
  X <- make_Xfix(Q = aligned$Q, n = ncol(y), include_intercept = include_intercept)
  ctx <- residual_fast_context(work$Y, work$B, X, stabilize_kinship(stabilize_kinship(aligned$K)),
                               tau2_lower, tau2_upper)
  specs <- lapply(auto$candidates, prepare_residual, index = index, y = y)
  rank_residual_models(ctx, auto$candidates, specs, auto$criterion, aligned,
                       work$approximate, work$theta)
}

compare_residual_models <- function(pheno, index, Q = NULL, K, mean = mean_logistic(),
                                    candidates, criterion = c("BIC", "AIC"),
                                    include_intercept = TRUE, tau2_lower = 1e-6,
                                    tau2_upper = 50) {
  if (missing(K) || is.null(K)) stop("K is required.", call. = FALSE)
  auto <- residual_auto(candidates, match.arg(criterion))
  aligned <- align_mixfunmap_inputs(list(pheno = pheno), Q = Q, K = K, index = index)
  mean <- resolve_mean_fun(mean, aligned$pheno, aligned$index)
  screen_aligned_residuals(aligned, mean, auto, include_intercept, tau2_lower, tau2_upper)
}

print.mixfunmap_residual_comparison <- function(x, ...) {
  tab <- x$table
  cat(if (x$approximate) "Common linearization" else "Linear mean",
      " / REML (", x$n, " individuals)\nSelected by ", x$criterion, ": ",
      tab$model[tab$selected], "\n", sep = "")
  fields <- c("model", "df", "AIC", "BIC", "delta", "selected")
  if (any(tab$at_boundary, na.rm = TRUE)) fields <- c(fields, "boundary")
  if (!all(tab$converged)) fields <- c(fields, "reason")
  print(tab[order(tab$delta), fields], row.names = FALSE, ...)
  invisible(x)
}

residual_fit_start <- function(spec, module, index) {
  if (identical(module$screen_index, index) &&
      identical(names(module$screen_start), names(spec$start)) &&
      all(module$screen_start >= spec$lower & module$screen_start <= spec$upper)) {
    spec$start <- module$screen_start
  }
  residual_matrix(spec, spec$start)
  spec
}
