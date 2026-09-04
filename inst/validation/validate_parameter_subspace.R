#!/usr/bin/env Rscript

# Reproducible validation for reduced SNP parameter-subspace tests.
#
# The default workload is intended for a formal validation run. A compact
# functional smoke run can be requested with, for example:
#   MIXFUNMAP_SUBSPACE_REPS=2
#   MIXFUNMAP_SUBSPACE_MARKERS=10
#   MIXFUNMAP_SUBSPACE_MAX_OUTER=8
#
# Results are written outside the package source tree by default.

read_positive_integer <- function(name, default) {
  value <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || is.na(value) || value < 1L) {
    stop(name, " must be a positive integer.", call. = FALSE)
  }
  value
}

read_number <- function(name, default) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || !is.finite(value)) {
    stop(name, " must be finite.", call. = FALSE)
  }
  value
}

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- if (length(script_arg)) {
  normalizePath(sub("^--file=", "", script_arg[[1L]]), winslash = "/", mustWork = TRUE)
} else {
  NA_character_
}

source_package_dir <- if (!is.na(script_path)) {
  candidate <- normalizePath(file.path(dirname(script_path), "..", ".."),
                             winslash = "/", mustWork = FALSE)
  if (file.exists(file.path(candidate, "DESCRIPTION"))) candidate else NA_character_
} else {
  NA_character_
}

if (!is.na(source_package_dir)) {
  if (!requireNamespace("pkgload", quietly = TRUE)) {
    stop("pkgload is required to validate the package source tree.", call. = FALSE)
  }
  pkgload::load_all(source_package_dir, compile = TRUE, quiet = TRUE, export_all = FALSE)
} else if (!requireNamespace("mixFunMap", quietly = TRUE)) {
  stop("Install mixFunMap or run this file with Rscript from the package source tree.",
       call. = FALSE)
}

reps <- read_positive_integer("MIXFUNMAP_SUBSPACE_REPS", 100L)
markers <- read_positive_integer("MIXFUNMAP_SUBSPACE_MARKERS", 100L)
n <- read_positive_integer("MIXFUNMAP_SUBSPACE_N", 80L)
n_time <- read_positive_integer("MIXFUNMAP_SUBSPACE_TIME_POINTS", 10L)
cores <- read_positive_integer("MIXFUNMAP_SUBSPACE_CORES", 1L)
max_outer <- read_positive_integer("MIXFUNMAP_SUBSPACE_MAX_OUTER", 25L)
seed <- read_positive_integer("MIXFUNMAP_SUBSPACE_SEED", 20260824L)
alpha <- read_number("MIXFUNMAP_SUBSPACE_ALPHA", 0.05)
if (alpha <= 0 || alpha >= 1) stop("MIXFUNMAP_SUBSPACE_ALPHA must lie in (0, 1).", call. = FALSE)

default_output <- file.path(
  normalizePath(Sys.getenv("MIXFUNMAP_SUBSPACE_ROOT", "D:/mixFunMap"),
                winslash = "/", mustWork = FALSE),
  "Fig", "output", "parameter_subspace_validation"
)
output_dir <- normalizePath(
  Sys.getenv("MIXFUNMAP_SUBSPACE_OUTPUT", default_output),
  winslash = "/", mustWork = FALSE
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

standardize_kinship <- function(geno) {
  centered <- sweep(geno, 1L, rowMeans(geno), FUN = "-")
  K <- crossprod(centered) / nrow(centered)
  K <- (K + t(K)) / 2
  diag_mean <- mean(diag(K))
  if (!is.finite(diag_mean) || diag_mean <= 0) stop("Invalid simulated kinship.", call. = FALSE)
  K / diag_mean
}

rmvnorm_kinship <- function(K, sd) {
  ee <- eigen((K + t(K)) / 2, symmetric = TRUE)
  root <- ee$vectors %*% diag(sqrt(pmax(ee$values, 1e-8)), nrow = length(ee$values))
  as.numeric(root %*% stats::rnorm(nrow(K), sd = sd))
}

simulate_one <- function(replicate_id, scenario) {
  scenario_index <- match(scenario, c("null", "AK", "T0", "rank_deficient"))
  set.seed(seed + 100000L * scenario_index + replicate_id)
  sample_ids <- sprintf("sample_%03d", seq_len(n))
  marker_ids <- sprintf("marker_%04d", seq_len(markers))
  group <- rep(0:1, length.out = n)
  Q <- matrix(group - mean(group), ncol = 1L,
              dimnames = list(sample_ids, "population"))

  background_maf <- stats::runif(300L, 0.15, 0.45)
  background <- vapply(background_maf, function(p) stats::rbinom(n, 1L, p), numeric(n))
  background <- t(background)
  colnames(background) <- sample_ids
  Kmat <- standardize_kinship(background)
  dimnames(Kmat) <- list(sample_ids, sample_ids)

  maf <- stats::runif(markers, 0.15, 0.45)
  geno <- vapply(maf, function(p) stats::rbinom(n, 1L, p), numeric(n))
  geno <- t(geno)
  dimnames(geno) <- list(marker_ids, sample_ids)
  if (identical(scenario, "rank_deficient")) geno[1L, ] <- group

  base <- c(A = 1.5, K = 0.24, T0 = 12)
  q_effect <- c(A = 0.04, K = 0.01, T0 = 0.35)
  random_sd <- c(A = 0.06, K = 0.015, T0 = 0.70)
  theta <- matrix(base, nrow = n, ncol = 3L, byrow = TRUE,
                  dimnames = list(sample_ids, names(base)))
  theta <- theta + Q[, 1L] %o% q_effect
  for (parameter in seq_along(base)) {
    theta[, parameter] <- theta[, parameter] + rmvnorm_kinship(Kmat, random_sd[[parameter]])
  }
  causal_beta <- switch(
    scenario,
    null = c(A = 0, K = 0, T0 = 0),
    AK = c(A = 0.14, K = 0.045, T0 = 0),
    T0 = c(A = 0, K = 0, T0 = 1.5),
    rank_deficient = c(A = 0, K = 0, T0 = 0)
  )
  if (!identical(scenario, "null") && !identical(scenario, "rank_deficient")) {
    theta <- theta + geno[1L, ] %o% causal_beta
  }
  theta[, "A"] <- pmax(theta[, "A"], 0.2)
  theta[, "K"] <- pmax(theta[, "K"], 0.03)

  index <- seq(0, 24, length.out = n_time)
  mean_fun <- mixFunMap::mean_logistic()
  pheno <- vapply(seq_len(n), function(i) mean_fun$mu(theta[i, ], index), numeric(n_time))
  pheno <- pheno + matrix(stats::rnorm(n_time * n, sd = 0.035), nrow = n_time)
  rownames(pheno) <- sprintf("time_%02d", seq_len(n_time))
  colnames(pheno) <- sample_ids

  list(pheno = pheno, index = index, geno = geno, Q = Q, K = Kmat,
       causal_beta = causal_beta)
}

scan_pvalue <- function(scan, row = 1L) {
  beta <- as.matrix(scan$beta)
  if (!nrow(beta) || !("pval" %in% colnames(beta))) return(NA_real_)
  as.numeric(beta[row, "pval"])
}

run_one <- function(replicate_id, scenario) {
  dat <- simulate_one(replicate_id, scenario)
  fit <- mixFunMap::fit_mixfunmap(
    dat$pheno, dat$index, Q = dat$Q, K = dat$K,
    mean = mixFunMap::mean_logistic(), fix_tau3 = FALSE,
    max_outer = max_outer, verbose = FALSE, fast = TRUE
  )

  scan_geno <- if (identical(scenario, "null")) dat$geno else dat$geno[1L, , drop = FALSE]
  reduced_wald <- mixFunMap::scan_mixfunmap(
    fit, scan_geno, test = "wald", snp_effect_parameters = c("A", "K"),
    cores = min(cores, nrow(scan_geno)), max_outer_snp = 4L
  )
  reduced_lrt <- mixFunMap::scan_mixfunmap(
    fit, scan_geno, test = "p3d_lrt", snp_effect_parameters = c("A", "K"),
    cores = min(cores, nrow(scan_geno)), max_outer_snp = 4L
  )
  full_wald <- mixFunMap::scan_mixfunmap(
    fit, scan_geno, test = "wald", snp_effect_parameters = NULL,
    cores = min(cores, nrow(scan_geno)), max_outer_snp = 4L
  )

  method_rows <- lapply(list(
    reduced_wald = reduced_wald,
    reduced_lrt = reduced_lrt,
    full_wald = full_wald
  ), function(scan) {
    beta <- as.matrix(scan$beta)
    data.frame(
      marker = rownames(beta),
      df = rep.int(as.integer(scan$test_spec$df), nrow(beta)),
      pval = as.numeric(beta[, "pval"]),
      valid = is.finite(beta[, "pval"]),
      betaT0 = as.numeric(beta[, "betaT0"]),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, Map(function(x, method) {
    x$method <- method
    x
  }, method_rows, names(method_rows)))
  rownames(out) <- NULL
  out$replicate <- replicate_id
  out$scenario <- scenario
  out$null_tau2_T0 <- as.numeric(fit$tau2[[3L]])
  out$causal <- out$marker == rownames(dat$geno)[1L] & scenario %in% c("AK", "T0")
  out
}

scenarios <- c("null", "AK", "T0", "rank_deficient")
rows <- vector("list", reps * length(scenarios))
position <- 0L
for (scenario in scenarios) {
  for (replicate_id in seq_len(reps)) {
    position <- position + 1L
    message(sprintf("[%s] scenario=%s replicate=%d/%d",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    scenario, replicate_id, reps))
    rows[[position]] <- run_one(replicate_id, scenario)
  }
}
results <- do.call(rbind, rows)

lambda_gc <- function(p, df) {
  ok <- is.finite(p) & p > 0 & p <= 1
  if (!any(ok)) return(NA_real_)
  stats::median(stats::qchisq(1 - p[ok], df = df), na.rm = TRUE) /
    stats::qchisq(0.5, df = df)
}

null_results <- results[results$scenario == "null" & results$valid, , drop = FALSE]
null_summary <- do.call(rbind, lapply(split(null_results, null_results$method), function(x) {
  data.frame(
    section = "null_calibration",
    method = x$method[[1L]],
    df = unique(x$df)[[1L]],
    n_valid = nrow(x),
    lambda_gc = lambda_gc(x$pval, unique(x$df)[[1L]]),
    type1_at_alpha = mean(x$pval < alpha),
    metric = NA_character_,
    value = NA_real_,
    stringsAsFactors = FALSE
  )
}))

causal_summary <- do.call(rbind, lapply(c("AK", "T0"), function(scenario) {
  x <- results[results$scenario == scenario & results$causal & results$valid, , drop = FALSE]
  do.call(rbind, lapply(split(x, x$method), function(y) {
    data.frame(
      section = "causal_marker",
      method = y$method[[1L]],
      df = unique(y$df)[[1L]],
      n_valid = nrow(y),
      lambda_gc = NA_real_,
      type1_at_alpha = NA_real_,
      metric = paste0(scenario, if (scenario == "AK") "_power" else "_detection_rate"),
      value = mean(y$pval < alpha),
      stringsAsFactors = FALSE
    )
  }))
}))

rank_rows <- results[results$scenario == "rank_deficient", , drop = FALSE]
rank_summary <- do.call(rbind, lapply(split(rank_rows, rank_rows$method), function(x) {
  data.frame(
    section = "rank_deficient_guard",
    method = x$method[[1L]],
    df = unique(x$df)[[1L]],
    n_valid = sum(x$valid),
    lambda_gc = NA_real_,
    type1_at_alpha = NA_real_,
    metric = "invalid_fraction",
    value = mean(!x$valid),
    stringsAsFactors = FALSE
  )
}))
summary_table <- rbind(null_summary, causal_summary, rank_summary)

qq_rows <- do.call(rbind, lapply(split(null_results, null_results$method), function(x) {
  observed <- sort(x$pval)
  n_p <- length(observed)
  data.frame(
    method = x$method[[1L]],
    df = unique(x$df)[[1L]],
    expected_neg_log10_p = -log10(stats::ppoints(n_p)),
    observed_neg_log10_p = -log10(observed),
    stringsAsFactors = FALSE
  )
}))

utils::write.table(results, file.path(output_dir, "parameter_subspace_replicate_results.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(summary_table, file.path(output_dir, "parameter_subspace_summary.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(qq_rows, file.path(output_dir, "parameter_subspace_null_qq.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(
  configuration = list(reps = reps, markers = markers, n = n, n_time = n_time,
                       cores = cores, max_outer = max_outer, seed = seed, alpha = alpha,
                       scope = if (reps >= 100L && markers >= 100L) "formal" else "smoke"),
  summary = summary_table,
  results = results
), file.path(output_dir, "parameter_subspace_validation.rds"))

cat("\nParameter-subspace validation complete\n")
cat("scope:", if (reps >= 100L && markers >= 100L) "formal" else "smoke", "\n")
cat("output:", output_dir, "\n")
print(summary_table, row.names = FALSE)
