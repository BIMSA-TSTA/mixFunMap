impute_snp_matrix <- function(geno, method = c("none", "mean", "major")) {
  method <- match.arg(method)
  if (method == "none" || !anyNA(geno)) return(geno)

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
  if (anyNA(M)) M <- impute_snp_matrix(M, method = "mean")

  ploidy <- if (max(M, na.rm = TRUE) > 1) 2 else 1
  p <- rowMeans(M, na.rm = TRUE) / ploidy
  W <- sweep(M / ploidy, 1, p, FUN = "-")
  denom <- sum(p * (1 - p), na.rm = TRUE)
  if (!is.finite(denom) || denom <= 0) {
    stop("Cannot compute kinship: all markers have zero variance.", call. = FALSE)
  }
  stabilize_kinship(crossprod(W) / denom)
}

stabilize_kinship <- function(K, eps = 1e-6, scale = TRUE) {
  K <- as.matrix(K)
  storage.mode(K) <- "numeric"
  K <- (K + t(K)) / 2
  diag(K) <- diag(K) + eps
  if (isTRUE(scale)) {
    md <- mean(diag(K))
    if (is.finite(md) && md > 0) K <- K / md
  }
  K
}
