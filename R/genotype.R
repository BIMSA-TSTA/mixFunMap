snp_process <- function(raw_snp,
                        mode = c("ref_alt", "direct", "012"),
                        maf_threshold = 0.05,
                        marker_col = NULL,
                        position_col = "Position",
                        ref_col = "Ref",
                        sample_cols = NULL,
                        transpose = FALSE,
                        impute_missing = c("none", "mean", "major")) {
  mode <- match.arg(mode)
  impute_missing <- match.arg(impute_missing)

  if (is.null(raw_snp)) {
    stop("raw_snp must not be NULL.", call. = FALSE)
  }

  df <- as.data.frame(raw_snp, check.names = FALSE)

  if (isTRUE(transpose)) {
    marker_names <- colnames(df)
    df <- as.data.frame(t(as.matrix(df)), check.names = FALSE)
    if (!is.null(marker_names)) {
      rownames(df) <- marker_names
    }
  }

  if (mode == "ref_alt") {
    out <- snp_process_ref_alt(
      df = df,
      marker_col = marker_col,
      position_col = position_col,
      ref_col = ref_col,
      sample_cols = sample_cols
    )
  } else if (mode == "direct") {
    out <- snp_process_direct(
      df = df,
      marker_col = marker_col,
      sample_cols = sample_cols,
      coerce_012 = FALSE
    )
  } else {
    out <- snp_process_direct(
      df = df,
      marker_col = marker_col,
      sample_cols = sample_cols,
      coerce_012 = TRUE
    )
  }

  mat <- out$geno
  storage.mode(mat) <- "numeric"
  mat <- impute_snp_matrix(mat, method = impute_missing)

  if (!is.null(maf_threshold)) {
    maf <- marker_maf(mat)
    keep <- is.finite(maf) & maf >= maf_threshold
    mat <- mat[keep, , drop = FALSE]
  }

  mat
}

snp_process_ref_alt <- function(df,
                                marker_col = NULL,
                                position_col = "Position",
                                ref_col = "Ref",
                                sample_cols = NULL) {
  if (!(position_col %in% colnames(df))) {
    stop("position_col was not found in raw_snp.", call. = FALSE)
  }
  if (!(ref_col %in% colnames(df))) {
    stop("ref_col was not found in raw_snp.", call. = FALSE)
  }

  if (is.null(sample_cols)) {
    meta_cols <- unique(stats::na.omit(c(marker_col, position_col, ref_col)))
    sample_cols <- setdiff(colnames(df), meta_cols)
  }
  if (!length(sample_cols)) {
    stop("No sample columns were selected.", call. = FALSE)
  }

  ref <- df[[ref_col]]
  geno_raw <- df[, sample_cols, drop = FALSE]
  geno <- sweep(as.matrix(geno_raw), 1, ref, FUN = function(x, r) {
    ifelse(is.na(x) | is.na(r), NA_real_, ifelse(x == r, 0, 1))
  })
  rownames(geno) <- make_marker_names(df, marker_col, position_col)
  list(geno = geno)
}

snp_process_direct <- function(df,
                               marker_col = NULL,
                               sample_cols = NULL,
                               coerce_012 = FALSE) {
  if (is.null(sample_cols)) {
    sample_cols <- if (!is.null(marker_col)) setdiff(colnames(df), marker_col) else colnames(df)
  }
  if (!length(sample_cols)) {
    stop("No sample columns were selected.", call. = FALSE)
  }

  geno <- as.matrix(df[, sample_cols, drop = FALSE])
  suppressWarnings(storage.mode(geno) <- "numeric")
  if (any(!is.finite(geno) & !is.na(geno))) {
    stop("SNP matrix contains non-numeric values that cannot be converted.", call. = FALSE)
  }
  if (coerce_012) {
    ok <- is.na(geno) | geno %in% c(0, 1, 2)
    if (!all(ok)) {
      stop("mode = '012' requires SNP values coded as 0, 1, 2, or NA.", call. = FALSE)
    }
  }

  if (!is.null(marker_col)) {
    rownames(geno) <- as.character(df[[marker_col]])
  } else if (is.null(rownames(geno))) {
    rownames(geno) <- paste0("snp", seq_len(nrow(geno)))
  }

  list(geno = geno)
}

make_marker_names <- function(df, marker_col, position_col) {
  if (!is.null(marker_col) && marker_col %in% colnames(df)) {
    return(as.character(df[[marker_col]]))
  }
  as.character(df[[position_col]])
}

marker_maf <- function(geno) {
  mx <- suppressWarnings(max(geno, na.rm = TRUE))
  ploidy <- if (is.finite(mx) && mx > 1) 2 else 1
  freq <- rowMeans(geno, na.rm = TRUE) / ploidy
  pmin(freq, 1 - freq)
}

impute_snp_matrix <- function(geno, method = c("none", "mean", "major")) {
  method <- match.arg(method)
  if (method == "none" || !anyNA(geno)) {
    return(geno)
  }

  for (i in seq_len(nrow(geno))) {
    miss <- is.na(geno[i, ])
    if (!any(miss)) next

    obs <- geno[i, !miss]
    if (!length(obs)) {
      geno[i, miss] <- 0
    } else if (method == "mean") {
      geno[i, miss] <- mean(obs)
    } else {
      tab <- table(obs)
      geno[i, miss] <- as.numeric(names(tab)[which.max(tab)])
    }
  }
  geno
}

kinship_vanraden <- function(geno) {
  M <- as.matrix(geno)
  storage.mode(M) <- "numeric"
  if (anyNA(M)) {
    M <- impute_snp_matrix(M, method = "mean")
  }

  p <- rowMeans(M, na.rm = TRUE)
  ploidy <- if (max(M, na.rm = TRUE) > 1) 2 else 1
  p <- p / ploidy
  W <- sweep(M / ploidy, 1, p, FUN = "-")
  denom <- sum(p * (1 - p), na.rm = TRUE)
  if (!is.finite(denom) || denom <= 0) {
    stop("Cannot compute kinship: all markers have zero variance.", call. = FALSE)
  }
  K <- crossprod(W) / denom
  stabilize_kinship(K)
}

get_kinship <- kinship_vanraden

stabilize_kinship <- function(K, eps = 1e-6, scale = TRUE) {
  K <- as.matrix(K)
  storage.mode(K) <- "numeric"
  K <- (K + t(K)) / 2
  diag(K) <- diag(K) + eps
  if (isTRUE(scale)) {
    md <- mean(diag(K))
    if (is.finite(md) && md > 0) {
      K <- K / md
    }
  }
  K
}

stabilize_K <- stabilize_kinship
