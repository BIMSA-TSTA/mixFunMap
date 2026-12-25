new_reml_scope <- function(n, p, cl = NULL) {
  scope <- new.env(parent = emptyenv())
  scope$objective_calls <- scope$objective_hits <- scope$evaluations <- 0L
  scope$generation <- scope$workers <- 0L
  scope$full_sends <- scope$partial_sends <- 0L
  scope$owned <- scope$registered <- scope$closed <- FALSE
  scope$pool <- NULL
  scope$p <- p
  scope$width <- 0L
  if (!isTRUE(n >= 80L) || !isTRUE(p >= 1L)) return(scope)
  if (is.null(cl)) cl <- getOption("mixFunMap.reml_cluster")
  if (!is.null(cl)) {
    if (!inherits(cl, "cluster") || length(cl) < 2L) return(scope)
    width <- length(cl)
    scope$borrowed <- cl
  } else {
    width <- getOption("mixFunMap.reml_workers", 1L)
    if (!is.numeric(width) || length(width) != 1L || !is.finite(width) ||
        width < 2L || width != floor(width)) return(scope)
  }
  points <- 2 * p + 1
  width <- min(width, points)
  if (is.null(cl) && p > 2L && width < points) {
    sizes <- c(points, points - 1)
    width <- max(ceiling(sizes / ceiling(sizes / width)))
  }
  scope$width <- as.integer(width)
  scope
}

.reml_jobs <- new.env(parent = emptyenv())

.reml_register <- function(key, generation, fn_name, args) {
  fn <- get(fn_name, envir = asNamespace("mixFunMap"), inherits = FALSE)
  assign(key, list(generation = generation, fn = fn, args = args), envir = .reml_jobs)
  NULL
}

.reml_static_args <- function(fn_name, args) {
  fields <- names(args)
  changing <- c("ytil", "Xstar", "Zstar")
  if (anyNA(fields) || any(!nzchar(fields)) || anyDuplicated(fields) ||
      !all(changing %in% fields)) return(NULL)
  list(fn_name = fn_name, fields = fields, fixed = args[!fields %in% changing])
}

.reml_update <- function(key, previous, generation, changing) {
  job <- .reml_jobs[[key]]
  if (is.null(job) || !identical(job$generation, previous) ||
      !isTRUE(generation > previous) ||
      !identical(names(changing), c("ytil", "Xstar", "Zstar")) ||
      !all(names(changing) %in% names(job$args))) {
    stop("Stale REML worker context during linearization update.")
  }
  job$args[names(changing)] <- changing
  job$generation <- generation
  assign(key, job, envir = .reml_jobs)
  NULL
}

.reml_forget <- function(key) {
  if (exists(key, envir = .reml_jobs, inherits = FALSE))
    rm(list = key, envir = .reml_jobs)
  NULL
}

.reml_worker_value <- function(par, key, generation) {
  job <- .reml_jobs[[key]]
  if (!identical(job$generation, generation)) stop("Stale REML worker context.")
  tryCatch(do.call(job$fn, c(list(par), job$args)),
           error = function(e) NULL, warning = function(w) NULL)
}

.reml_worker_packet <- function(points, key, generation) {
  lapply(points, .reml_worker_value, key = key, generation = generation)
}

.reml_packets <- function(points, width) {
  n <- length(points)
  unname(split(points, floor((seq_len(n) - 1) * width / n)))
}

.reml_check_worker <- function(path, version, host, runtime, libs, owned) {
  if (!identical(Sys.info()[["nodename"]], host) ||
      !identical(list(R.version.string, R.home(), extSoftVersion()["BLAS"]), runtime))
    return(FALSE)
  if (owned) .libPaths(libs)
  ns <- loadNamespace("mixFunMap", lib.loc = dirname(path))
  identical(getNamespaceVersion(ns), version) &&
    identical(normalizePath(getNamespaceInfo(ns, "path"), winslash = "/"), path)
}
environment(.reml_check_worker) <- baseenv()

close_reml_scope <- function(scope) {
  if (is.null(scope) || isTRUE(scope$closed)) return(invisible(NULL))
  scope$closed <- TRUE
  if (length(scope$pool)) {
    if (scope$owned) {
      try(parallel::stopCluster(scope$pool), silent = TRUE)
    } else if (scope$registered) {
      try(parallel::clusterCall(scope$pool, .reml_forget, scope$key), silent = TRUE)
    }
  }
  scope$pool <- scope$borrowed <- NULL
  scope$static <- NULL
  invisible(NULL)
}

.reml_fallback <- function(scope, err) {
  scope$fallback_reason <- conditionMessage(err)
  close_reml_scope(scope)
  FALSE
}

.reml_prepare <- function(scope, fn_name, args) {
  if (scope$closed || scope$width < 2L) return(FALSE)
  tryCatch({
    if (is.null(scope$pool)) {
      ns <- asNamespace("mixFunMap")
      path <- normalizePath(getNamespaceInfo(ns, "path"), winslash = "/")
      scope$key <- basename(tempfile("mixFunMap-reml-"))
      scope$owned <- is.null(scope$borrowed)
      scope$pool <- if (scope$owned) {
        parallel::makePSOCKcluster(scope$width, rscript_args = "--vanilla",
                                   useXDR = FALSE)
      } else scope$borrowed[seq_len(scope$width)]
      ok <- parallel::clusterCall(
        scope$pool, .reml_check_worker, path, getNamespaceVersion(ns),
        Sys.info()[["nodename"]], list(R.version.string, R.home(), extSoftVersion()["BLAS"]),
        .libPaths(), scope$owned
      )
      if (!all(vapply(ok, isTRUE, logical(1)))) stop("REML worker runtime mismatch.")
    }
    static <- .reml_static_args(fn_name, args)
    scope$registered <- TRUE
    if (!is.null(static) && identical(static, scope$static, num.eq = FALSE,
                                      single.NA = FALSE, attrib.as.set = FALSE)) {
      parallel::clusterCall(scope$pool, .reml_update, scope$key,
                            scope$sent_generation, scope$generation,
                            args[c("ytil", "Xstar", "Zstar")])
      scope$partial_sends <- scope$partial_sends + 1L
    } else {
      parallel::clusterCall(scope$pool, .reml_register, scope$key, scope$generation,
                            fn_name, args)
      scope$full_sends <- scope$full_sends + 1L
      scope$static <- static
    }
    scope$sent_generation <- scope$generation
    scope$workers <- length(scope$pool)
    TRUE
  }, error = function(e) .reml_fallback(scope, e))
}

.reml_key <- function(par) {
  paste(as.character(writeBin(as.double(par), raw(), size = 8L)), collapse = "")
}

.reml_points <- function(par, lower, upper, ndeps) {
  pts <- vector("list", 2L * length(par) + 1L)
  pts[[1L]] <- par
  for (i in seq_along(par)) {
    plus <- minus <- par
    plus[i] <- min(par[i] + ndeps[i], upper[i])
    minus[i] <- max(par[i] - ndeps[i], lower[i])
    pts[[2L * i]] <- plus
    pts[[2L * i + 1L]] <- minus
  }
  pts
}

.reml_success <- function(value) {
  is.numeric(value) && length(value) == 1L && is.finite(value) && value < 1e29
}

.reml_prefetch <- function(scope, generation, points, values) {
  keys <- vapply(points, .reml_key, "")
  keep <- !duplicated(keys) &
    !vapply(keys, exists, logical(1), envir = values, inherits = FALSE)
  todo <- points[keep]
  answer <- tryCatch({
    if (length(todo) <= scope$width) {
      parallel::clusterApply(scope$pool, todo, .reml_worker_value,
                             key = scope$key, generation = generation)
    } else {
      batches <- parallel::clusterApply(scope$pool, .reml_packets(todo, scope$width),
                                        .reml_worker_packet, key = scope$key,
                                        generation = generation)
      do.call(c, unname(batches))
    }
  },
    error = function(e) {
      .reml_fallback(scope, e)
      NULL
    })
  if (is.null(answer)) return(invisible(NULL))
  scope$evaluations <- scope$evaluations + length(answer)
  keys <- keys[keep]
  for (j in seq_along(answer)) {
    if (.reml_success(answer[[j]])) values[[keys[j]]] <- answer[[j]]
  }
  invisible(NULL)
}

make_reml_objective <- function(scope, fn, args, lower, upper, ndeps = 0.001) {
  force(fn)
  force(args)
  if (is.character(fn)) fn <- get(fn, envir = asNamespace("mixFunMap"), inherits = FALSE)
  direct <- function(par) do.call(fn, c(list(par), args))
  residual <- args[["resid_cov"]]
  if (is.null(scope) || identical(residual$kind, "custom") ||
      identical(residual$temporal$kind, "custom")) return(direct)
  scope$generation <- scope$generation + 1L
  generation <- scope$generation
  p <- scope$p
  lower <- rep_len(lower, p)
  upper <- rep_len(upper, p)
  ndeps <- rep_len(ndeps, p)
  values <- new.env(hash = TRUE, parent = emptyenv())
  name <- if (identical(fn, reml_nll)) "reml_nll" else
    if (identical(fn, fixed_tau_reml_nll)) "fixed_tau_reml_nll" else NULL
  if (is.null(name)) return(direct)
  use_pool <- FALSE
  if (identical(args[["reml_engine"]], "henderson") &&
      scope$width > 1L && !scope$closed && all(is.finite(ndeps)) &&
      all(ndeps > 0) && !anyNA(lower) && !anyNA(upper)) {
    payload <- args
    if ("K" %in% names(payload)) payload["K"] <- list(NULL)
    use_pool <- .reml_prepare(scope, name, payload)
  }
  function(par) {
    scope$objective_calls <- scope$objective_calls + 1L
    if (!is.numeric(par) || !length(par) || length(par) > 512L ||
        !all(is.finite(par))) return(direct(par))
    key <- .reml_key(par)
    hit <- values[[key]]
    if (!is.null(hit)) {
      scope$objective_hits <- scope$objective_hits + 1L
      return(hit)
    }
    if (use_pool && !scope$closed && identical(generation, scope$generation) &&
        length(par) == p && all(par >= lower) && all(par <= upper)) {
      .reml_prefetch(scope, generation, .reml_points(par, lower, upper, ndeps), values)
      hit <- values[[key]]
      if (!is.null(hit)) return(hit)
    }
    scope$evaluations <- scope$evaluations + 1L
    value <- direct(par)
    if (.reml_success(value)) values[[key]] <- value
    value
  }
}
