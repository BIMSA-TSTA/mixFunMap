.worker_marker_scans <- new.env(parent = emptyenv())

register_marker_scan <- function(key, evaluator) {
  if (exists(key, .worker_marker_scans, inherits = FALSE)) {
    stop("A scan is already registered under this key.")
  }
  assign(key, evaluator, envir = .worker_marker_scans)
  NULL
}

finish_marker_scan <- function(key) {
  if (exists(key, .worker_marker_scans, inherits = FALSE)) {
    rm(list = key, envir = .worker_marker_scans)
  }
  NULL
}

evaluate_marker_packet <- function(packet, key) {
  evaluate <- get(key, .worker_marker_scans, inherits = FALSE)
  lapply(seq_along(packet$index), function(j) {
    evaluate(packet$index[j], packet$step[[j]], packet$g[j, ])
  })
}

pooled_marker_scan <- function(cl, indices, geno, one, fit, K, intercept, share) {
  env <- environment(one)
  stopifnot(identical(parent.env(env), baseenv()))
  env$geno <- env$snp_mat <- NULL
  if (!is.null(env$fit)) env$fit$geno <- NULL
  if (!is.null(env$fit_null)) env$fit_null$geno <- NULL
  if (!isTRUE(env$verbose)) env$marker_names <- NULL
  cache <- env$cache
  if (!is.null(cache$first)) {
    env$cache <- list2env(as.list(cache, all.names = TRUE), parent = emptyenv())
    env$cache$first <- NULL
  }
  key <- basename(tempfile("mixFunMap-"))
  on.exit(try(parallel::clusterCall(cl, finish_marker_scan, key), silent = TRUE),
          add = TRUE)
  parallel::clusterCall(cl, register_marker_scan, key, one)
  n <- length(indices)
  ctx <- if (share) scan_first_context(fit, K, intercept, n, cache)
  output <- vector("list", n)
  block_count <- max(1L, min(4L, floor(2e6 / (64L * max(1, length(fit$theta))))))
  starts <- seq.int(1L, n, by = 64L)
  make_packets <- function(start) {
    ii <- start:min(n, start + 63L)
    rows <- indices[ii]
    g <- geno[rows, , drop = FALSE]
    steps <- if (!is.null(ctx)) fast_first_steps(fit, g, K, intercept, ctx)
    if (is.null(steps)) steps <- vector("list", length(rows))
    stride <- max(1L, min(4L, length(rows) %/% (4L * length(cl))))
    lapply(seq.int(1L, length(rows), by = stride), function(pos) {
      jj <- pos:min(length(rows), pos + stride - 1L)
      list(index = rows[jj], step = steps[jj], g = g[jj, , drop = FALSE])
    })
  }
  for (j in seq.int(1L, length(starts), by = block_count)) {
    batches <- starts[j:min(length(starts), j + block_count - 1L)]
    packets <- do.call(c, lapply(batches, make_packets))
    ii <- batches[1L]:min(n, batches[length(batches)] + 63L)
    chunks <- parallel::clusterApplyLB(cl, packets, evaluate_marker_packet, key = key)
    output[ii] <- do.call(c, unname(chunks))
  }
  output
}
