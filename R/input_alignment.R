mixfunmap_numeric_matrix <- function(x, label, allow_missing = FALSE) {
  if (is.null(x)) return(NULL)
  out <- as.matrix(x)
  if (!length(dim(out)) || length(dim(out)) != 2L) {
    stop(label, " must be a two-dimensional matrix-like object.", call. = FALSE)
  }
  suppressWarnings(storage.mode(out) <- "numeric")
  bad <- !is.finite(out)
  if (isTRUE(allow_missing)) bad <- bad & !is.na(out)
  if (any(bad)) {
    stop(label, " contains non-finite or non-numeric values.", call. = FALSE)
  }
  if (!isTRUE(allow_missing) && anyNA(out)) {
    stop(label, " contains missing values; impute or filter them before fitting.", call. = FALSE)
  }
  out
}

mixfunmap_axis_ids <- function(x, margin = c("columns", "rows"), label) {
  margin <- match.arg(margin)
  ids <- if (margin == "columns") colnames(x) else rownames(x)
  axis <- if (margin == "columns") "column" else "row"
  if (is.null(ids)) {
    stop(label, " must have sample IDs in its ", axis, " names.", call. = FALSE)
  }
  ids <- trimws(as.character(ids))
  if (anyNA(ids) || any(!nzchar(ids))) {
    stop(label, " sample IDs must be non-missing and non-empty.", call. = FALSE)
  }
  duplicated_ids <- unique(ids[duplicated(ids)])
  if (length(duplicated_ids)) {
    stop(
      label, " sample IDs must be unique; duplicated IDs: ",
      paste(utils::head(duplicated_ids, 5L), collapse = ", "),
      call. = FALSE
    )
  }
  ids
}

mixfunmap_validate_marker_ids <- function(geno) {
  marker_ids <- rownames(geno)
  if (is.null(marker_ids)) {
    stop("geno must have marker IDs in its row names.", call. = FALSE)
  }
  marker_ids <- trimws(as.character(marker_ids))
  if (anyNA(marker_ids) || any(!nzchar(marker_ids))) {
    stop("geno marker IDs must be non-missing and non-empty.", call. = FALSE)
  }
  duplicated_ids <- unique(marker_ids[duplicated(marker_ids)])
  if (length(duplicated_ids)) {
    stop(
      "geno marker IDs must be unique; duplicated IDs: ",
      paste(utils::head(duplicated_ids, 5L), collapse = ", "),
      call. = FALSE
    )
  }
  rownames(geno) <- marker_ids
  geno
}

mixfunmap_validate_index <- function(index, n_index) {
  index <- as.numeric(index)
  if (length(index) != n_index) {
    stop("length(index) must equal the number of phenotype rows.", call. = FALSE)
  }
  if (any(!is.finite(index))) {
    stop("index must contain only finite numeric values.", call. = FALSE)
  }
  if (anyDuplicated(index) || is.unsorted(index, strictly = TRUE)) {
    stop("index must be unique and strictly increasing.", call. = FALSE)
  }
  index
}

mixfunmap_validate_K <- function(K) {
  K <- mixfunmap_numeric_matrix(K, "K")
  if (nrow(K) != ncol(K)) stop("K must be square.", call. = FALSE)
  row_ids <- mixfunmap_axis_ids(K, "rows", "K")
  col_ids <- mixfunmap_axis_ids(K, "columns", "K")
  if (!setequal(row_ids, col_ids)) {
    stop("K row and column sample IDs must contain the same samples.", call. = FALSE)
  }
  K <- K[row_ids, row_ids, drop = FALSE]
  if (!isTRUE(all.equal(K, t(K), tolerance = 1e-8, check.attributes = FALSE))) {
    stop("K must be symmetric after matching row and column sample IDs.", call. = FALSE)
  }
  K
}

mixfunmap_make_sample_audit <- function(id_sets, retained_ids) {
  all_ids <- unique(unlist(id_sets, use.names = FALSE))
  audit <- data.frame(sample_id = all_ids, stringsAsFactors = FALSE)
  presence_names <- paste0("in_", names(id_sets))
  for (i in seq_along(id_sets)) {
    audit[[presence_names[i]]] <- all_ids %in% id_sets[[i]]
  }
  audit$retained <- all_ids %in% retained_ids
  audit$retained_order <- match(all_ids, retained_ids)
  audit$drop_reason <- vapply(seq_along(all_ids), function(i) {
    if (audit$retained[i]) return("retained")
    missing_from <- names(id_sets)[!vapply(id_sets, function(ids) all_ids[i] %in% ids, logical(1))]
    paste0("missing_from:", paste(missing_from, collapse = ","))
  }, character(1))
  audit
}

align_mixfunmap_inputs <- function(phenotypes,
                                    geno = NULL,
                                    Q = NULL,
                                    K = NULL,
                                    index,
                                    min_samples = 3L) {
  if (!is.list(phenotypes) || !length(phenotypes)) {
    stop("phenotypes must be a non-empty named list of phenotype matrices.", call. = FALSE)
  }
  if (is.null(names(phenotypes)) || any(!nzchar(names(phenotypes)))) {
    stop("phenotypes must be a named list.", call. = FALSE)
  }

  phenotypes <- lapply(names(phenotypes), function(label) {
    mixfunmap_numeric_matrix(phenotypes[[label]], label)
  }) |>
    stats::setNames(names(phenotypes))

  n_index <- unique(vapply(phenotypes, nrow, integer(1)))
  if (length(n_index) != 1L) {
    stop("All phenotype matrices must have the same number of rows.", call. = FALSE)
  }
  index <- mixfunmap_validate_index(index, n_index)

  geno <- mixfunmap_numeric_matrix(geno, "geno", allow_missing = FALSE)
  if (!is.null(geno)) geno <- mixfunmap_validate_marker_ids(geno)
  Q <- mixfunmap_numeric_matrix(Q, "Q", allow_missing = FALSE)
  K <- if (is.null(K)) NULL else mixfunmap_validate_K(K)

  id_sets <- lapply(names(phenotypes), function(label) {
    mixfunmap_axis_ids(phenotypes[[label]], "columns", label)
  }) |>
    stats::setNames(names(phenotypes))
  if (!is.null(geno)) id_sets$geno <- mixfunmap_axis_ids(geno, "columns", "geno")
  if (!is.null(Q)) id_sets$Q <- mixfunmap_axis_ids(Q, "rows", "Q")
  if (!is.null(K)) id_sets$K <- rownames(K)

  common_ids <- Reduce(intersect, id_sets)
  retained_ids <- id_sets[[1]][id_sets[[1]] %in% common_ids]
  min_samples <- as.integer(min_samples[1])
  if (!is.finite(min_samples) || min_samples < 1L) min_samples <- 1L
  if (length(retained_ids) < min_samples) {
    stop(
      "Only ", length(retained_ids), " samples are shared by all inputs; at least ",
      min_samples, " are required.",
      call. = FALSE
    )
  }

  phenotypes <- lapply(phenotypes, function(x) x[, retained_ids, drop = FALSE])
  if (!is.null(geno)) geno <- geno[, retained_ids, drop = FALSE]
  if (!is.null(Q)) Q <- Q[retained_ids, , drop = FALSE]
  if (!is.null(K)) K <- K[retained_ids, retained_ids, drop = FALSE]

  out <- list(
    phenotypes = phenotypes,
    pheno = phenotypes[[1]],
    geno = geno,
    Q = Q,
    K = K,
    index = index,
    sample_ids = retained_ids,
    sample_audit = mixfunmap_make_sample_audit(id_sets, retained_ids),
    orientation = c(
      phenotype = "index_by_sample",
      genotype = "marker_by_sample",
      Q = "sample_by_covariate",
      K = "sample_by_sample"
    )
  )
  class(out) <- c("mixfunmap_inputs", "list")
  out
}

prepare_mixfunmap_inputs <- function(pheno,
                                     geno,
                                     Q = NULL,
                                     K,
                                     index,
                                     min_samples = 3L) {
  align_mixfunmap_inputs(
    phenotypes = list(pheno = pheno),
    geno = geno,
    Q = Q,
    K = K,
    index = index,
    min_samples = min_samples
  )
}

align_genotype_to_fit <- function(geno, fit) {
  geno <- mixfunmap_numeric_matrix(geno, "geno", allow_missing = FALSE)
  geno <- mixfunmap_validate_marker_ids(geno)
  geno_ids <- mixfunmap_axis_ids(geno, "columns", "geno")
  fit_ids <- fit$sample_ids
  if (is.null(fit_ids)) {
    stop("fit does not contain sample IDs; refit with fit_mixfunmap().", call. = FALSE)
  }
  missing_ids <- setdiff(fit_ids, geno_ids)
  if (length(missing_ids)) {
    stop(
      "geno is missing samples used in the fitted null model: ",
      paste(utils::head(missing_ids, 5L), collapse = ", "),
      ". Run prepare_mixfunmap_inputs() before fitting so the intersection is fixed.",
      call. = FALSE
    )
  }
  geno[, fit_ids, drop = FALSE]
}
