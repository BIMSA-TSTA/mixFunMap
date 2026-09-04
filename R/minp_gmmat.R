minp_validate_inputs <- function(pheno, geno, index, Q = NULL, K = NULL) {
  pheno <- as.matrix(pheno)
  geno <- as.matrix(geno)
  index <- as.numeric(index)
  ids <- colnames(pheno)
  if (nrow(pheno) != length(index)) {
    stop("pheno must be index by sample.", call. = FALSE)
  }
  if (is.null(ids) || is.null(colnames(geno)) ||
      !identical(ids, colnames(geno))) {
    stop("pheno and geno sample IDs must be present and identical.",
         call. = FALSE)
  }
  if (is.null(rownames(geno))) {
    stop("geno requires marker IDs.", call. = FALSE)
  }
  if (!is.null(Q)) {
    Q <- as.matrix(Q)
    if (is.null(rownames(Q)) || !identical(ids, rownames(Q))) {
      stop("Q row names must match phenotype sample IDs.", call. = FALSE)
    }
  }
  if (!is.null(K)) {
    K <- as.matrix(K)
    if (is.null(rownames(K)) || is.null(colnames(K)) ||
        !identical(ids, rownames(K)) || !identical(ids, colnames(K))) {
      stop("K names must match phenotype sample IDs.", call. = FALSE)
    }
  }
  if (any(!is.finite(pheno)) || any(!is.finite(geno)) ||
      (!is.null(Q) && any(!is.finite(Q))) ||
      (!is.null(K) && any(!is.finite(K)))) {
    stop("Missing or non-finite values are not supported.", call. = FALSE)
  }
  list(pheno = pheno, geno = geno, index = index, Q = Q, K = K, ids = ids)
}

minp_marker_map <- function(geno, marker_map = NULL) {
  marker <- rownames(geno)
  if (is.null(marker_map)) {
    return(data.frame(
      marker = marker, chr = NA_character_, pos = seq_along(marker),
      stringsAsFactors = FALSE
    ))
  }
  marker_map <- as.data.frame(marker_map, stringsAsFactors = FALSE)
  required <- c("marker", "chr", "pos")
  if (!all(required %in% names(marker_map))) {
    stop("marker_map requires marker, chr, and pos.", call. = FALSE)
  }
  out <- marker_map[
    match(marker, marker_map$marker), required, drop = FALSE
  ]
  if (anyNA(out$marker)) {
    stop("marker_map is missing genotype markers.", call. = FALSE)
  }
  out
}

adjust_minp_bonferroni <- function(p_by_index,
                                   n_tests = ncol(p_by_index)) {
  p_by_index <- as.matrix(p_by_index)
  n_tests <- as.integer(n_tests)
  if (length(n_tests) != 1L || is.na(n_tests) || n_tests < 1L) {
    stop("n_tests must be one positive integer.", call. = FALSE)
  }
  if (n_tests < ncol(p_by_index)) {
    stop(
      "n_tests cannot be smaller than the number of supplied index columns.",
      call. = FALSE
    )
  }
  valid_count <- rowSums(
    is.finite(p_by_index) & p_by_index >= 0 & p_by_index <= 1
  )
  min_raw <- apply(p_by_index, 1L, function(z) {
    z <- z[is.finite(z) & z >= 0 & z <= 1]
    if (length(z)) min(z) else NA_real_
  })
  list(
    raw = min_raw,
    adjusted = pmin(1, min_raw * n_tests),
    n_tests = rep.int(n_tests, nrow(p_by_index)),
    n_valid = valid_count
  )
}

#' Time-point GMMAT scans combined by Bonferroni minP
#'
#' Fits one Gaussian GMMAT null model at each observation index and combines
#' the marker-level score-test p-values as `min(1, T * min(p_t))`.
#'
#' @param pheno Numeric index-by-sample phenotype matrix.
#' @param geno Numeric marker-by-sample dosage matrix.
#' @param index Numeric observation index.
#' @param Q Optional sample-by-covariate population-structure matrix.
#' @param K Optional named sample kinship matrix.
#' @param marker_map Optional data frame with `marker`, `chr`, and `pos`.
#' @param correction Currently only `"bonferroni"`.
#' @param maxiter,tol GMMAT null-model optimizer controls.
#' @param primary_optimizer Primary GMMAT optimizer.
#' @param fallback_optimizer Optimizer used after primary failure.
#' @param dispersion_boundary Residual-dispersion boundary threshold.
#' @param verbose Forwarded to GMMAT.
#' @param ncores Positive number of parallel observation-index workers. Each
#'   worker calls `GMMAT::glmm.score()` with one core because GMMAT does not
#'   support multi-core scoring for plain-text genotype input.
#' @param retain_marker Marker IDs for which time-specific betas are retained.
#' @return A marker-level data frame. Per-index tests and optimizer audits are
#'   stored as attributes.
#' @export
scan_minp_gmmat <- function(pheno,
                            geno,
                            index,
                            Q = NULL,
                            K = NULL,
                            marker_map = NULL,
                            correction = "bonferroni",
                            maxiter = 200L,
                            tol = 1e-5,
                            primary_optimizer = "AI",
                             fallback_optimizer = "Brent",
                             dispersion_boundary = 1e-10,
                             verbose = FALSE,
                             ncores = 1L,
                             retain_marker = NULL) {
  if (!requireNamespace("GMMAT", quietly = TRUE)) {
    stop(
      "The GMMAT package is required for adjusted-minP GWAS. ",
      "Install it to use scan_minp_gmmat().",
      call. = FALSE
    )
  }
  if (!identical(correction, "bonferroni")) {
    stop("The manuscript benchmark prespecifies Bonferroni minP.",
         call. = FALSE)
  }
  ncores <- as.integer(ncores)
  if (length(ncores) != 1L || is.na(ncores) || ncores < 1L) {
    stop("ncores must be one positive integer.", call. = FALSE)
  }
  maxiter <- as.integer(maxiter)
  tol <- as.numeric(tol)
  primary_optimizer <- as.character(primary_optimizer)
  if (!is.null(fallback_optimizer)) {
    fallback_optimizer <- as.character(fallback_optimizer)
  }
  dispersion_boundary <- as.numeric(dispersion_boundary)
  verbose <- isTRUE(verbose)
  retain_marker <- as.character(retain_marker)
  x <- minp_validate_inputs(pheno, geno, index, Q, K)
  pheno <- x$pheno
  geno <- x$geno
  Q <- x$Q
  K <- x$K
  ids <- x$ids
  map <- minp_marker_map(geno, marker_map)

  genotype_file <- tempfile("gmmat_genotype_", fileext = ".tsv")
  on.exit(unlink(genotype_file, force = TRUE), add = TRUE)
  utils::write.table(
    cbind(marker = rownames(geno), geno), genotype_file,
    quote = FALSE, row.names = FALSE, col.names = FALSE,
    sep = "\t", na = "NA"
  )

  p_by_index <- matrix(
    NA_real_, nrow = nrow(geno), ncol = nrow(pheno),
    dimnames = list(
      rownames(geno), paste0("index_", seq_len(nrow(pheno)))
    )
  )
  stat_by_index <- beta_by_index <- p_by_index
  index_audit <- data.frame(
    index_number = seq_len(nrow(pheno)), index_value = index,
    primary_optimizer = primary_optimizer,
    optimizer_used = NA_character_, retried = FALSE,
    converged = FALSE, dispersion = NA_real_, kinship_variance = NA_real_,
    n_marker_p_valid = 0L, runtime_sec = NA_real_,
    primary_warning = NA_character_, primary_error = NA_character_,
    optimizer_warning = NA_character_, error = NA_character_,
    stringsAsFactors = FALSE
  )

  fit_and_score <- function(dat, fixed, optimizer, score_file) {
    captured_warnings <- character()
    value <- withCallingHandlers({
      fit <- GMMAT::glmmkin(
        fixed = fixed, data = dat, kins = K, id = "id",
        family = stats::gaussian(), method = "REML",
        method.optim = optimizer, maxiter = maxiter, tol = tol,
        verbose = verbose
      )
      if (!isTRUE(fit$converged)) {
        stop(
          "GMMAT null model did not converge with optimizer ", optimizer, "."
        )
      }
      dispersion <- if (!is.null(fit$theta) &&
          "dispersion" %in% names(fit$theta)) {
        unname(fit$theta["dispersion"])
      } else {
        NA_real_
      }
      if (!is.null(K) &&
          (length(dispersion) != 1L || !is.finite(dispersion) ||
           dispersion <= dispersion_boundary)) {
        stop(sprintf(
          "GMMAT residual dispersion is on the boundary with optimizer %s: %.6g.",
          optimizer, if (length(dispersion)) dispersion else NA_real_
        ))
      }
      fit_ids <- unique(as.character(fit$id_include))
      select <- match(ids, fit_ids)
      if (anyNA(select)) stop("GMMAT dropped samples unexpectedly.")
      if (file.exists(score_file)) unlink(score_file, force = TRUE)
      GMMAT::glmm.score(
        obj = fit, infile = genotype_file, outfile = score_file,
        center = TRUE, select = select,
        nperbatch = min(100L, nrow(geno)),
        infile.nrow = nrow(geno), infile.nrow.skip = 0L,
        infile.sep = "\t", infile.na = "NA", infile.ncol.skip = 1L,
        infile.ncol.print = 1L, infile.header.print = "SNP",
        ncores = 1L, verbose = verbose
      )
      score <- utils::read.delim(
        score_file, check.names = FALSE, stringsAsFactors = FALSE
      )
      required_score <- c("SNP", "SCORE", "VAR", "PVAL")
      if (!all(required_score %in% names(score))) {
        stop("GMMAT score output is missing required columns.")
      }
      score <- score[
        match(rownames(geno), score$SNP), , drop = FALSE
      ]
      if (anyNA(score$SNP)) {
        stop("GMMAT score output is missing scanned markers.")
      }
      finite_test <- is.finite(score$PVAL) & score$PVAL >= 0 &
        score$PVAL <= 1 & is.finite(score$SCORE) &
        is.finite(score$VAR) & score$VAR > 0
      if (!any(finite_test)) {
        stop("GMMAT returned no finite marker score tests at this index.")
      }
      score$PVAL[!finite_test] <- NA_real_
      score$SCORE[!finite_test] <- NA_real_
      score$VAR[!finite_test] <- NA_real_
      list(
        fit = fit, score = score, optimizer = optimizer,
        dispersion = dispersion,
        kinship_variance = if ("kins1" %in% names(fit$theta)) {
          unname(fit$theta["kins1"])
        } else {
          NA_real_
        },
        n_marker_p_valid = sum(finite_test)
      )
    }, warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    value$warnings <- unique(captured_warnings)
    value
  }

  scan_one_index <- function(tt) {
    describe_error <- function(e) {
      call <- conditionCall(e)
      paste0(
        conditionMessage(e),
        if (is.null(call)) "" else paste0(" [call: ", paste(deparse(call), collapse = " "), "]")
      )
    }
    point_clock <- proc.time()[["elapsed"]]
    score_file <- tempfile(
      paste0("gmmat_score_index_", tt, "_"), fileext = ".tsv"
    )
    on.exit(unlink(score_file, force = TRUE), add = TRUE)
    audit <- index_audit[tt, , drop = FALSE]
    dat <- data.frame(
      id = ids, y = as.numeric(pheno[tt, ]), stringsAsFactors = FALSE
    )
    if (!is.null(Q) && ncol(Q) > 0L) {
      q_names <- paste0("q", seq_len(ncol(Q)))
      dat[q_names] <- Q
      fixed <- stats::reformulate(q_names, response = "y")
    } else {
      fixed <- y ~ 1
    }

    primary <- tryCatch(
      fit_and_score(dat, fixed, primary_optimizer, score_file),
      error = function(e) e
    )
    result <- primary
    if (inherits(primary, "error") &&
        is.character(fallback_optimizer) &&
        length(fallback_optimizer) == 1L &&
        nzchar(fallback_optimizer) &&
        !identical(fallback_optimizer, primary_optimizer)) {
      audit$retried <- TRUE
      audit$primary_error <- describe_error(primary)
      result <- tryCatch(
        fit_and_score(dat, fixed, fallback_optimizer, score_file),
        error = function(e) e
      )
    }

    audit$runtime_sec <- proc.time()[["elapsed"]] - point_clock
    if (inherits(result, "error")) {
      audit$error <- describe_error(result)
      return(list(
        index_number = tt, p = rep(NA_real_, nrow(geno)),
        stat = rep(NA_real_, nrow(geno)), beta = rep(NA_real_, nrow(geno)),
        audit = audit
      ))
    }
    score <- result$score
    audit$optimizer_used <- result$optimizer
    audit$converged <- isTRUE(result$fit$converged)
    audit$dispersion <- result$dispersion
    audit$kinship_variance <- result$kinship_variance
    audit$n_marker_p_valid <- result$n_marker_p_valid
    if (length(result$warnings)) {
      audit$optimizer_warning <- paste(
        result$warnings, collapse = " | "
      )
    }
    if (!audit$retried && length(result$warnings)) {
      audit$primary_warning <- paste(
        result$warnings, collapse = " | "
      )
    }
    list(
      index_number = tt,
      p = score$PVAL,
      stat = score$SCORE^2 / score$VAR,
      beta = score$SCORE / score$VAR,
      audit = audit
    )
  }

  total_clock <- proc.time()[["elapsed"]]
  index_workers <- min(ncores, nrow(pheno))
  cluster <- NULL
  if (index_workers > 1L) {
    cluster <- parallel::makeCluster(index_workers)
    on.exit({
      if (!is.null(cluster)) parallel::stopCluster(cluster)
    }, add = TRUE)
    parallel::clusterEvalQ(cluster, suppressPackageStartupMessages(library(GMMAT)))
    index_results <- parallel::parLapplyLB(
      cluster, seq_len(nrow(pheno)), scan_one_index
    )
    parallel::stopCluster(cluster)
    cluster <- NULL
  } else {
    index_results <- lapply(seq_len(nrow(pheno)), scan_one_index)
  }
  for (item in index_results) {
    tt <- item$index_number
    p_by_index[, tt] <- item$p
    stat_by_index[, tt] <- item$stat
    beta_by_index[, tt] <- item$beta
    index_audit[tt, names(item$audit)] <- item$audit[1L, names(item$audit)]
  }
  total_runtime <- proc.time()[["elapsed"]] - total_clock

  adjusted_minp <- adjust_minp_bonferroni(
    p_by_index, n_tests = nrow(pheno)
  )
  valid_count <- adjusted_minp$n_valid
  min_raw <- adjusted_minp$raw
  min_col <- apply(p_by_index, 1L, function(z) {
    if (!any(is.finite(z))) return(NA_integer_)
    which.min(replace(z, !is.finite(z), Inf))
  })
  p_adjusted <- adjusted_minp$adjusted
  selected_stat <- vapply(seq_len(nrow(geno)), function(j) {
    if (is.na(min_col[j])) NA_real_ else stat_by_index[j, min_col[j]]
  }, numeric(1))
  selected_index <- ifelse(is.na(min_col), NA_real_, index[min_col])

  out <- data.frame(
    marker = map$marker, chr = map$chr, pos = map$pos,
    stat = NA_real_, df = NA_integer_, pval = p_adjusted,
    converged = valid_count == nrow(pheno) & all(index_audit$converged),
    runtime_sec = total_runtime, method = "minp_gmmat",
    stat_at_min_p = selected_stat, df_at_min_p = 1L,
    min_p_raw = min_raw, pval_adjusted = p_adjusted,
    min_index = selected_index,
    n_index_tests = adjusted_minp$n_tests,
    n_index_valid = valid_count, correction = correction,
    stringsAsFactors = FALSE
  )
  attr(out, "p_by_index") <- p_by_index
  attr(out, "stat_by_index") <- stat_by_index
  attr(out, "beta_by_index") <- beta_by_index
  attr(out, "index_audit") <- index_audit
  attr(out, "total_runtime_sec") <- total_runtime
  attr(out, "ncores") <- ncores
  retained <- intersect(retain_marker, rownames(beta_by_index))
  attr(out, "retained_markers") <- stats::setNames(
    lapply(retained, function(marker) {
      as.numeric(beta_by_index[marker, ])
    }),
    retained
  )
  out
}
