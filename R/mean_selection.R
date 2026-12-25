mean_auto <- function(candidates, criterion = c("BIC", "AIC"), degree_candidates = NULL) {
  candidates <- expand_mean_candidates(candidates, degree_candidates)
  structure(list(name = "mean_auto", auto_type = "compare",
                 candidates = candidates, criterion = match.arg(criterion)),
            class = c("mixfunmap_mean_auto", "list"))
}

expand_mean_candidates <- function(candidates, degree_candidates = NULL) {
  if (missing(candidates) || is.null(candidates)) {
    stop("Specify candidates, e.g. 'sigmoid', 'lop', or a list of mean modules.",
         call. = FALSE)
  }
  if (inherits(candidates, c("mixfunmap_mean", "mixfunmap_mean_auto"))) {
    candidates <- list(candidates)
  }
  if (is.character(candidates)) candidates <- as.list(candidates)
  if (!is.list(candidates) || !length(candidates)) {
    stop("candidates must be a non-empty list of mean modules.", call. = FALSE)
  }
  labels <- names(candidates)
  modules <- list()
  used_grid <- FALSE
  for (i in seq_along(candidates)) {
    item <- candidates[[i]]
    label <- if (!is.null(labels) && !is.na(labels[i])) labels[i] else ""
    if (is.character(item)) {
      if (length(item) != 1L || is.na(item)) stop("Supply one name per candidate.", call. = FALSE)
      item <- tolower(trimws(item))
      if (item == "legendre") item <- "lop"
      if (item == "sigmoid") {
        group <- list(logistic = mean_logistic(), gompertz = mean_gompertz())
        if (nzchar(label)) names(group) <- paste0(label, "_", names(group))
        modules <- c(modules, group)
        next
      }
      if (!item %in% c("logistic", "gompertz", "lop")) {
        stop("Unknown candidate '", item, "'. Use a built-in name or mean_custom().",
             call. = FALSE)
      }
      if (item == "lop") {
        item <- mean_lop(degree_candidates = degree_candidates %||% 1:6)
        used_grid <- TRUE
      }
    }
    mod <- as_mean_fun(item)
    if (is_auto_mean(mod)) {
      if (!identical(mod$auto_type, "lop")) {
        stop("A mean_auto() candidate cannot be nested inside mean_auto().", call. = FALSE)
      }
      degrees <- unique(mod$degree_candidates)
      if (!is.numeric(degrees) || !length(degrees) || any(!is.finite(degrees)) ||
          any(degrees < 0 | degrees != floor(degrees) | degrees >= .Machine$integer.max)) {
        stop("degree_candidates must be non-negative integers.", call. = FALSE)
      }
      group <- lapply(degrees, function(d) {
        mean_lop(d, degree_candidates = degrees, scale_index = mod$scale_index)
      })
      names(group) <- paste0(if (nzchar(label)) label else "lop", "_", degrees)
    } else {
      if (!nzchar(label)) {
        label <- if (identical(mod$builtin_id, "lop")) paste0("lop_", mod$degree) else mod$name
      }
      group <- stats::setNames(list(mod), label)
    }
    modules <- c(modules, group)
  }
  if (!is.null(degree_candidates) && !used_grid) {
    stop("degree_candidates requires a 'lop' or 'legendre' name. For a module, set it inside mean_lop().",
         call. = FALSE)
  }
  names(modules) <- make.unique(names(modules))
  modules
}

fit_screen_sigmoid <- function(mod, y, index, init, amplitude) {
  span <- diff(range(index))
  lower <- c(1e-4, 1e-4, min(index) - 2 * span)
  upper <- c(Inf, Inf, max(index) + 2 * span)
  starts <- rbind(init,
                  c(amplitude, 4 / span, mean(range(index))),
                  c(2 * amplitude, 2 / span, max(index)))
  loss <- function(b) sum(((mod$mu(b, index) - y) / amplitude)^2)
  gradient <- function(b) {
    drop(2 * crossprod(mod$jac(b, index) / amplitude,
                       (mod$mu(b, index) - y) / amplitude))
  }
  best <- NULL
  for (i in seq_len(nrow(starts))) {
    fit <- tryCatch(stats::optim(
      pmax(lower, pmin(upper, starts[i, ])), loss, gradient,
      method = "L-BFGS-B", lower = lower, upper = upper,
      control = list(parscale = c(amplitude, 1 / span, span),
                     factr = 1, pgtol = 1e-11, maxit = 500L)
    ), error = function(e) NULL)
    if (!is.null(fit) && fit$convergence == 0L && is.finite(fit$value) &&
        (is.null(best) || fit$value < best$value)) best <- fit
  }
  if (is.null(best)) stop("No sigmoid start converged.")
  b <- best$par
  list(theta = b, at_boundary = any(b <= lower | b >= upper),
       t0_outside = b[3] < min(index) || b[3] > max(index))
}

fit_screen_custom <- function(mod, y, index, init, amplitude) {
  project <- function(b) {
    mat <- matrix(b, nrow = 1L, dimnames = list(NULL, mod$par_names))
    as.numeric(mod$clip(mat, index)[1L, ])
  }
  loss <- function(b) {
    pred <- mod$mu(project(b), index)
    if (!is.numeric(pred) || length(pred) != length(y) || any(!is.finite(pred))) {
      return(Inf)
    }
    sum(((pred - y) / amplitude)^2)
  }
  slope <- apply(abs(mod$jac(init, index)), 2L, max)
  scale <- ifelse(slope > 0, amplitude / slope, pmax(1, abs(init)))
  fit <- stats::optim(init, loss, method = "BFGS",
                      control = list(parscale = scale, ndeps = rep(1e-6, length(init)),
                                     reltol = 1e-13, maxit = 500L))
  if (fit$convergence != 0L || !is.finite(fit$value)) stop("Custom fit did not converge.")
  project(fit$par)
}

screen_one_mean <- function(mod, pheno, index, y, amplitude) {
  n <- length(y)
  if (mod$npar >= n) stop("Need more time points than mean parameters.")
  init <- checked_mean_start(mod, pheno, index)
  at_boundary <- t0_outside <- NA
  if (identical(mod$builtin_id, "lop")) {
    theta <- init
  } else if (isTRUE(mod$builtin_id %in% c("logistic", "gompertz"))) {
    fit <- fit_screen_sigmoid(mod, y, index, init, amplitude)
    theta <- fit$theta
    at_boundary <- fit$at_boundary
    t0_outside <- fit$t0_outside
  } else {
    theta <- fit_screen_custom(mod, y, index, init, amplitude)
  }
  theta <- as.numeric(theta)
  pred <- mod$mu(theta, index)
  jac <- mod$jac(theta, index)
  if (length(theta) != mod$npar || any(!is.finite(theta)) ||
      !is.numeric(pred) || length(pred) != n || any(!is.finite(pred)) ||
      !is.numeric(jac) || !identical(dim(jac), c(n, mod$npar)) || any(!is.finite(jac))) {
    stop("Invalid coefficients, predictions or Jacobian at the fitted parameters.")
  }
  if (qr(jac)$rank < mod$npar) stop("Rank-deficient Jacobian at the fitted parameters.")
  rss <- sum((y - pred)^2)
  tss <- sum((y - mean(y))^2)
  sigma2 <- max(rss / n, .Machine$double.eps * amplitude^2)
  ll <- -0.5 * n * (log(2 * pi) + log(sigma2) + 1)
  if (!is.finite(ll)) stop("Non-finite log likelihood.")
  list(theta = stats::setNames(theta, mod$par_names), fitted = as.numeric(pred),
       logLik = ll, rmse = sqrt(rss / n), r2 = if (tss > 0) 1 - rss / tss else NA_real_,
       at_boundary = at_boundary, t0_outside = t0_outside)
}

compare_mean_models <- function(pheno, index, candidates,
                                criterion = c("BIC", "AIC"), degree_candidates = NULL) {
  criterion <- match.arg(criterion)
  if (is.null(pheno)) stop("pheno is required.", call. = FALSE)
  pheno <- as.matrix(pheno)
  if (!is.numeric(pheno) || length(dim(pheno)) != 2L || !ncol(pheno) ||
      nrow(pheno) < 2L || any(is.infinite(pheno))) {
    stop("pheno must be a numeric time-by-sample matrix with at least two rows and no infinite values.",
         call. = FALSE)
  }
  n <- nrow(pheno)
  index <- mixfunmap_validate_index(index, n)
  y <- rowMeans(pheno, na.rm = TRUE)
  if (any(!is.finite(y))) {
    stop("Each time point must have at least one observed phenotype.", call. = FALSE)
  }
  amplitude <- max(abs(y))
  if (amplitude == 0) amplitude <- 1
  modules <- expand_mean_candidates(candidates, degree_candidates)
  labels <- names(modules)
  tab <- data.frame(
    model = labels,
    degree = vapply(modules, function(x) x$degree %||% NA_integer_, integer(1)),
    npar = vapply(modules, function(x) x$npar, integer(1)),
    converged = FALSE, reason = NA_character_, rmse = NA_real_, r2 = NA_real_,
    logLik = NA_real_, at_boundary = NA, t0_outside = NA,
    row.names = NULL, stringsAsFactors = FALSE
  )
  fitted <- matrix(NA_real_, n, length(modules), dimnames = list(NULL, labels))
  coefficients <- stats::setNames(vector("list", length(modules)), labels)
  for (i in seq_along(modules)) {
    fit <- tryCatch(screen_one_mean(modules[[i]], pheno, index, y, amplitude),
                    error = identity)
    if (inherits(fit, "error")) {
      tab$reason[i] <- conditionMessage(fit)
      next
    }
    coefficients[[i]] <- fit$theta
    fitted[, i] <- fit$fitted
    fields <- c("logLik", "rmse", "r2", "at_boundary", "t0_outside")
    tab[i, fields] <- fit[fields]
    tab$converged[i] <- TRUE
  }
  if (!any(tab$converged)) {
    stop("No candidate mean model could be fitted. ",
         paste(paste0(labels, ": ", tab$reason), collapse = " | "), call. = FALSE)
  }
  tab$df <- tab$npar + 1L
  tab$AIC <- -2 * tab$logLik + 2 * tab$df
  tab$BIC <- -2 * tab$logLik + log(n) * tab$df
  winner <- which.min(tab[[criterion]])
  tab$delta <- tab[[criterion]] - tab[[criterion]][winner]
  tab$selected <- seq_len(nrow(tab)) == winner
  best <- modules[[winner]]
  if (identical(best$builtin_id, "lop")) best$criterion <- criterion
  best$model_selection <- tab
  best$selected_by <- criterion
  structure(list(best_mean = best, table = tab, criterion = criterion,
                 coefficients = coefficients, fitted = fitted, index = index,
                 observed = y, n_observed = rowSums(!is.na(pheno))),
            class = "mixfunmap_mean_comparison")
}

print.mixfunmap_mean_comparison <- function(x, ...) {
  tab <- x$table
  cat("Population mean comparison (", length(x$index), " visits)\n",
      "Selected by ", x$criterion, ": ", tab$model[tab$selected], "\n", sep = "")
  cols <- c("model", "npar", "rmse", "AIC", "BIC", "delta")
  if (any(tab$at_boundary, na.rm = TRUE)) cols <- c(cols, "at_boundary")
  if (any(tab$t0_outside, na.rm = TRUE)) cols <- c(cols, "t0_outside")
  if (any(!tab$converged)) cols <- c(cols, "reason")
  print(tab[order(tab$delta), cols], row.names = FALSE, ...)
  invisible(x)
}

plot_mean_comparison <- function(comparison) {
  if (!inherits(comparison, "mixfunmap_mean_comparison")) {
    stop("comparison must be returned by compare_mean_models().", call. = FALSE)
  }
  tab <- comparison$table
  tab <- tab[order(tab$delta, na.last = NA), ]
  labels <- sprintf("%s   %s %.2f", tab$model, comparison$criterion,
                    tab[[comparison$criterion]])
  curves <- data.frame(
    index = comparison$index, observed = unname(comparison$observed),
    fitted = as.vector(comparison$fitted[, tab$model, drop = FALSE]),
    panel = factor(rep(labels, each = length(comparison$index)), levels = labels),
    selected = rep(tab$selected, each = length(comparison$index))
  )
  ggplot2::ggplot(curves, ggplot2::aes(x = .data$index)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$fitted, colour = .data$selected),
                       linewidth = 0.85) +
    ggplot2::geom_point(ggplot2::aes(y = .data$observed), size = 1.3) +
    ggplot2::facet_wrap(~panel, ncol = min(4L, nrow(tab))) +
    ggplot2::scale_colour_manual(values = c("TRUE" = "#007C73", "FALSE" = "#7588A2"),
                                  guide = "none") +
    ggplot2::labs(x = "Index", y = "Population mean",
                  title = paste(tab$model[1], "selected by", comparison$criterion),
                  subtitle = "Points show observed means. Lines connect fitted values at each visit.") +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"),
                   plot.title = ggplot2::element_text(face = "bold"))
}
