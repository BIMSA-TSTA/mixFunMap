simulate_genotype <- function(n = 100,
                              m = 500,
                              maf_range = c(0.05, 0.5),
                              coding = c("01", "012"),
                              structure = TRUE,
                              q = 2,
                              structure_strength = 0.20,
                              seed = NULL) {
  coding <- match.arg(coding)
  if (!is.null(seed)) set.seed(seed)
  if (n <= 1 || m <= 1) stop("n and m must both be greater than 1.", call. = FALSE)
  if (length(maf_range) != 2 || maf_range[1] <= 0 || maf_range[2] > 0.5) {
    stop("maf_range must be a length-2 vector within (0, 0.5].", call. = FALSE)
  }

  maf <- stats::runif(m, min = maf_range[1], max = maf_range[2])

  if (isTRUE(structure) && q > 1) {
    population <- rep(seq_len(q), length.out = n)
    population <- sample(population, n)
    Q <- stats::model.matrix(~ factor(population))[, -1, drop = FALSE]
    colnames(Q) <- paste0("Q", seq_len(ncol(Q)))

    centered_group <- seq(-1, 1, length.out = q)
    p_group <- vapply(seq_len(q), function(k) {
      shift <- centered_group[k] * structure_strength * pmin(maf, 1 - maf)
      pmin(pmax(maf + shift, 0.01), 0.99)
    }, numeric(m))
  } else {
    population <- rep(1L, n)
    Q <- NULL
    p_group <- matrix(maf, nrow = m, ncol = 1)
  }

  geno <- matrix(0, nrow = m, ncol = n)
  for (i in seq_len(n)) {
    pk <- p_group[, population[i]]
    if (coding == "01") {
      geno[, i] <- stats::rbinom(m, size = 1, prob = pk)
    } else {
      geno[, i] <- stats::rbinom(m, size = 2, prob = pk)
    }
  }
  rownames(geno) <- paste0("snp", seq_len(m))
  colnames(geno) <- paste0("id", seq_len(n))

  list(
    geno = geno,
    Q = Q,
    population = population,
    maf = marker_maf(geno),
    settings = list(
      n = n,
      m = m,
      maf_range = maf_range,
      coding = coding,
      structure = structure,
      q = q,
      structure_strength = structure_strength
    )
  )
}

simulate_gompertz_qtl <- function(n = 100,
                                  m = 500,
                                  time = seq(1, 14),
                                  q = 2,
                                  structure = TRUE,
                                  qtl_index = NULL,
                                  theta0 = c(A = 1.0, um = 0.20, lam = 5.0),
                                  qtl_effect = c(A = 0.35, um = 0.07, lam = 0.15),
                                  q_effect = NULL,
                                  tau2 = c(A = 0.001, um = 0.0001, lam = 0.0001),
                                  phi = 0.5,
                                  gamma = 0.05,
                                  target_snr = 6,
                                  maf_range = c(0.08, 0.5),
                                  structure_strength = 0.20,
                                  seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  time <- as.numeric(time)
  if (length(time) < 4) stop("At least four time points are recommended.", call. = FALSE)

  geno_obj <- simulate_genotype(
    n = n,
    m = m,
    maf_range = maf_range,
    coding = "01",
    structure = structure,
    q = q,
    structure_strength = structure_strength
  )
  geno <- geno_obj$geno
  Q <- geno_obj$Q
  K <- kinship_vanraden(geno)

  if (is.null(qtl_index)) {
    maf <- geno_obj$maf
    candidates <- which(is.finite(maf) & maf >= max(0.12, maf_range[1]))
    qtl_index <- if (length(candidates)) {
      candidates[which.max(maf[candidates] * (1 - maf[candidates]))]
    } else {
      ceiling(m / 2)
    }
  }
  qtl_index <- as.integer(qtl_index[1])
  if (qtl_index < 1 || qtl_index > m) stop("qtl_index is out of range.", call. = FALSE)

  qtl_effect <- normalize_effect_vector(qtl_effect)
  theta0 <- normalize_effect_vector(theta0)
  tau2 <- normalize_effect_vector(tau2)

  if (is.null(q_effect)) {
    if (!is.null(Q)) {
      q_effect <- matrix(0, nrow = ncol(Q), ncol = 3)
      colnames(q_effect) <- c("A", "um", "lam")
      q_effect[, "A"] <- 0.04
      q_effect[, "um"] <- 0.004
      q_effect[, "lam"] <- 0.05
    } else {
      q_effect <- matrix(0, nrow = 0, ncol = 3)
    }
  }
  q_effect <- normalize_q_effect(q_effect, Q)

  theta <- matrix(rep(theta0, n), nrow = n, ncol = 3, byrow = TRUE)
  colnames(theta) <- c("A", "um", "lam")
  theta <- theta + geno[qtl_index, ] %o% qtl_effect
  if (!is.null(Q) && ncol(Q) > 0) {
    theta <- theta + Q %*% q_effect
  }

  U <- simulate_parameter_random_effects(K, tau2)
  theta <- theta + U
  theta <- clip_theta(theta, time)

  mu <- vapply(seq_len(n), function(i) gompertz_mu(theta[i, ], time), numeric(length(time)))

  snr_info <- calibrate_gamma_from_snr(mu, phi = phi, target_snr = target_snr, gamma = gamma)
  gamma <- snr_info$gamma
  Sigma <- (gamma^2) * sad1_base(phi, length(time))
  E <- simulate_residual_matrix(n = n, Sigma = Sigma)
  pheno <- mu + E
  colnames(pheno) <- colnames(geno)

  list(
    pheno = pheno,
    time = time,
    geno = geno,
    Q = Q,
    K = K,
    qtl = qtl_index,
    qtl_id = rownames(geno)[qtl_index],
    theta = theta,
    mu = mu,
    effect = qtl_effect,
    q_effect = q_effect,
    varpar = list(phi = phi, gamma = gamma, tau2 = tau2, target_snr = target_snr, observed_snr = snr_info$observed_snr),
    meta = c(geno_obj$settings, list(qtl_index = qtl_index, theta0 = theta0))
  )
}

run_simulation_once <- function(sim,
                                model = c("QK", "K", "Q", "none"),
                                cores = 1,
                                max_outer_null = 12,
                                max_outer_snp = 3,
                                verbose = FALSE,
                                include_intercept = TRUE,
                                damp_alpha = 0.25,
                                fix_tau3 = TRUE,
                                fast_null = FALSE,
                                var_method_null = NULL,
                                fixed_varpar = NULL,
                                max_reml_optim_null = NULL,
                                reml_every_null = NULL,
                                reml_stop_after_null = NULL,
                                solver = c("henderson", "cpp_dense", "R_dense")) {
  model <- match.arg(model)
  solver <- match.arg(solver)
  if (is.null(var_method_null)) {
    var_method_null <- if (isTRUE(fast_null)) "fast_reml" else "reml"
  }
  var_method_null <- match.arg(var_method_null, c("reml", "fast_reml", "fixed", "oracle"))
  fast_null <- identical(var_method_null, "fast_reml")
  pheno <- sim$pheno
  time <- sim$time
  geno <- sim$geno

  Q_use <- switch(model,
    QK = sim$Q,
    K = NULL,
    Q = sim$Q,
    none = NULL
  )
  K_use <- switch(model,
    QK = sim$K,
    K = sim$K,
    Q = diag(ncol(pheno)),
    none = diag(ncol(pheno))
  )

  if (is.null(max_reml_optim_null)) max_reml_optim_null <- if (isTRUE(fast_null)) 20L else 40L
  if (is.null(reml_every_null)) reml_every_null <- if (isTRUE(fast_null)) 2L else 1L
  if (is.null(reml_stop_after_null)) {
    reml_stop_after_null <- if (isTRUE(fast_null)) max(2L, ceiling(max_outer_null / 2)) else Inf
  }
  var_init_null <- NULL
  fit_var_method <- var_method_null
  if (var_method_null %in% c("fixed", "oracle")) {
    fit_var_method <- "fixed"
    src <- fixed_varpar %||% sim$varpar
    var_init_null <- list(
      phi = src$phi,
      gamma = src$gamma,
      tau2 = src$tau2
    )
  }

  t_total <- proc.time()[["elapsed"]]
  t_null <- proc.time()[["elapsed"]]
  fit0 <- qkfunmap_null(
    pheno = pheno,
    t = time,
    Q = Q_use,
    K = K_use,
    include_intercept = include_intercept,
    max_outer = max_outer_null,
    max_reml_optim = max_reml_optim_null,
    verbose = verbose,
    damp_alpha = damp_alpha,
    fix_tau3 = fix_tau3,
    fast = fast_null,
    var_method = fit_var_method,
    var_init = var_init_null,
    reml_every = reml_every_null,
    reml_stop_after = reml_stop_after_null,
    solver = solver
  )
  null_sec <- proc.time()[["elapsed"]] - t_null

  t_scan <- proc.time()[["elapsed"]]
  scan <- qkfunmap_scan(
    fit_null = fit0,
    geno = geno,
    pheno = pheno,
    t = time,
    Q = Q_use,
    K = K_use,
    cores = cores,
    max_outer_snp = max_outer_snp,
    include_intercept = include_intercept,
    damp_alpha = damp_alpha,
    fix_tau3 = fix_tau3,
    solver = solver
  )
  scan_sec <- proc.time()[["elapsed"]] - t_scan
  total_sec <- proc.time()[["elapsed"]] - t_total

  list(
    fit_null = fit0,
    scan = scan,
    model = model,
    sim = sim,
    var_method_null = var_method_null,
    timing = c(
      null_sec = null_sec,
      scan_sec = scan_sec,
      total_sec = total_sec,
      null_linearize_sec = fit0$timing[["linearize_sec"]] %||% NA_real_,
      null_reml_sec = fit0$timing[["reml_sec"]] %||% NA_real_,
      null_solve_sec = fit0$timing[["solve_sec"]] %||% NA_real_,
      null_theta_sec = fit0$timing[["theta_sec"]] %||% NA_real_,
      null_iter = fit0$n_iter %||% NA_real_
    )
  )
}

evaluate_scan_once <- function(scan,
                               qtl = NULL,
                               alpha = 0.05,
                               top_k = 10,
                               effect = NULL,
                               sim = NULL,
                               genotype_fit = FALSE,
                               max_outer_genotype = 6) {
  beta <- as.data.frame(scan$beta)
  m <- nrow(beta)
  p <- as.numeric(beta$pval)
  w <- as.numeric(beta$wald3df)
  valid <- is.finite(p) & p > 0 & p <= 1
  bonf <- alpha / max(1, sum(valid))
  lambda_gc <- stats::median(w[is.finite(w) & w >= 0], na.rm = TRUE) / stats::qchisq(0.5, df = 3)
  has_qtl <- !is.null(qtl) && is.finite(qtl) && qtl >= 1 && qtl <= m
  non_qtl <- valid
  if (has_qtl) non_qtl[as.integer(qtl)] <- FALSE
  fp_nominal <- non_qtl & p < alpha
  fp_bonf <- non_qtl & p < bonf
  n_non_qtl <- sum(non_qtl)

  out <- list(
    n_marker = m,
    n_valid = sum(valid),
    alpha = alpha,
    bonferroni = bonf,
    min_pvalue = if (any(valid)) min(p[valid]) else NA_real_,
    marker_type1 = if (any(valid)) mean(p[valid] < alpha) else NA_real_,
    any_bonf = if (any(valid)) any(p[valid] < bonf) else NA,
    fp_any_nominal = if (n_non_qtl > 0) any(fp_nominal) else NA,
    fp_any_bonf = if (n_non_qtl > 0) any(fp_bonf) else NA,
    fp_count_nominal = sum(fp_nominal),
    fp_count_bonf = sum(fp_bonf),
    fp_rate_nominal = if (n_non_qtl > 0) mean(p[non_qtl] < alpha) else NA_real_,
    fp_rate_bonf = if (n_non_qtl > 0) mean(p[non_qtl] < bonf) else NA_real_,
    n_non_qtl_marker = n_non_qtl,
    lambda_gc = lambda_gc
  )

  if (has_qtl) {
    rank <- rank(p, ties.method = "min", na.last = "keep")[qtl]
    out$qtl <- qtl
    out$qtl_id <- rownames(scan$beta)[qtl] %||% as.character(qtl)
    out$qtl_pvalue <- p[qtl]
    out$qtl_rank <- rank
    out$detected_bonf <- is.finite(p[qtl]) && p[qtl] < bonf
    out$detected_nominal <- is.finite(p[qtl]) && p[qtl] < alpha
    out$detected_topk <- is.finite(rank) && rank <= top_k
    out$detected_relaxed <- isTRUE(out$detected_nominal) || isTRUE(out$detected_topk)
    out$betaA_hat <- beta$betaA[qtl]
    out$betaUM_hat <- beta$betaUM[qtl]
    out$betaLAM_hat <- beta$betaLAM[qtl]
    if (!is.null(effect)) {
      effect <- normalize_effect_vector(effect)
      out$betaA_bias <- beta$betaA[qtl] - effect["A"]
      out$betaUM_bias <- beta$betaUM[qtl] - effect["um"]
      out$betaLAM_bias <- beta$betaLAM[qtl] - effect["lam"]
    }
    if (isTRUE(genotype_fit) && !is.null(sim)) {
      out <- c(out, .evaluate_qtl_genotype_fit(
        scan = scan,
        sim = sim,
        qtl = qtl,
        max_outer = max_outer_genotype
      ))
    }
  }

  as.data.frame(out, check.names = FALSE)
}

.evaluate_qtl_genotype_fit <- function(scan,
                                       sim,
                                       qtl = sim$qtl,
                                       max_outer = 6) {
  empty <- list(
    qtl_fit_usable = FALSE,
    qtl_fit_converged = FALSE,
    qtl_genotype_groups = NA_integer_,
    geno0_n = NA_integer_,
    geno1_n = NA_integer_,
    geno2_n = NA_integer_,
    geno_theta_rmse = NA_real_,
    geno_theta_r2 = NA_real_,
    geno_curve_rmse = NA_real_,
    geno_curve_r2 = NA_real_,
    geno_sample_theta_rmse = NA_real_,
    geno_sample_theta_r2 = NA_real_,
    geno_sample_curve_rmse = NA_real_,
    geno_sample_curve_r2 = NA_real_,
    geno_A_bias = NA_real_,
    geno_um_bias = NA_real_,
    geno_lam_bias = NA_real_,
    geno_A_abs_bias = NA_real_,
    geno_um_abs_bias = NA_real_,
    geno_lam_abs_bias = NA_real_
  )

  if (is.null(scan$fit_null) || is.null(sim$geno) || is.null(sim$theta) || is.null(sim$mu)) {
    return(empty)
  }
  if (is.null(qtl) || !is.finite(qtl) || qtl < 1 || qtl > nrow(sim$geno)) {
    return(empty)
  }

  fit_null <- scan$fit_null
  snp_vec <- as.numeric(sim$geno[as.integer(qtl), ])
  finite_snp <- is.finite(snp_vec)
  groups <- sort(unique(snp_vec[finite_snp]))
  if (length(groups) < 2) return(empty)

  pheno <- fit_null$pheno %||% sim$pheno
  t <- fit_null$t %||% sim$time
  Q <- fit_null$Q %||% sim$Q
  K <- fit_null$K %||% sim$K
  include_intercept <- fit_null$include_intercept %||% TRUE
  damp_alpha <- fit_null$damp_alpha %||% 0.25
  fix_tau3 <- fit_null$fix_tau3 %||% TRUE
  solver <- fit_null$solver %||% "henderson"

  Xfix <- make_Xfix(
    snp_vec = snp_vec,
    Q = Q,
    n = length(snp_vec),
    include_intercept = include_intercept
  )

  fit_qtl <- tryCatch({
    fit_curve_param_LMM(
      pheno = pheno,
      t = t,
      Xfix = Xfix,
      K = K,
      max_outer = max_outer,
      fix_var = TRUE,
      var_init = list(phi = fit_null$phi, gamma = fit_null$gamma, tau2 = fit_null$tau2),
      theta_init = fit_null$theta,
      verbose = FALSE,
      damp_alpha = damp_alpha,
      fix_tau3 = fix_tau3,
      solver = solver
    )
  }, error = function(e) NULL)

  if (is.null(fit_qtl) || !isTRUE(fit_qtl$usable)) {
    return(empty)
  }

  est_theta <- fit_qtl$theta
  true_theta <- sim$theta
  if (!all(dim(est_theta) == dim(true_theta))) return(empty)

  est_curve <- predict_curve_matrix(est_theta, t)
  true_curve <- sim$mu
  rmse <- function(x) sqrt(mean(as.numeric(x)^2, na.rm = TRUE))
  r2_score <- function(est, true) {
    est <- as.numeric(est)
    true <- as.numeric(true)
    ok <- is.finite(est) & is.finite(true)
    if (sum(ok) < 2L) return(NA_real_)
    sse <- sum((est[ok] - true[ok])^2)
    sst <- sum((true[ok] - mean(true[ok]))^2)
    if (!is.finite(sst) || sst <= 0) return(NA_real_)
    1 - sse / sst
  }

  est_group_theta <- t(vapply(groups, function(g) {
    colMeans(est_theta[finite_snp & snp_vec == g, , drop = FALSE], na.rm = TRUE)
  }, numeric(3)))
  true_group_theta <- t(vapply(groups, function(g) {
    colMeans(true_theta[finite_snp & snp_vec == g, , drop = FALSE], na.rm = TRUE)
  }, numeric(3)))
  colnames(est_group_theta) <- colnames(true_group_theta) <- c("A", "um", "lam")
  theta_bias <- est_group_theta - true_group_theta

  est_group_curve <- vapply(groups, function(g) {
    rowMeans(est_curve[, finite_snp & snp_vec == g, drop = FALSE], na.rm = TRUE)
  }, numeric(length(t)))
  true_group_curve <- vapply(groups, function(g) {
    rowMeans(true_curve[, finite_snp & snp_vec == g, drop = FALSE], na.rm = TRUE)
  }, numeric(length(t)))

  counts <- stats::setNames(as.integer(tabulate(match(snp_vec[finite_snp], groups), nbins = length(groups))), as.character(groups))
  count_for <- function(g) {
    key <- as.character(g)
    if (key %in% names(counts)) counts[[key]] else 0L
  }

  list(
    qtl_fit_usable = TRUE,
    qtl_fit_converged = isTRUE(fit_qtl$converged),
    qtl_genotype_groups = length(groups),
    geno0_n = count_for(0),
    geno1_n = count_for(1),
    geno2_n = count_for(2),
    geno_theta_rmse = rmse(theta_bias),
    geno_theta_r2 = r2_score(est_group_theta, true_group_theta),
    geno_curve_rmse = rmse(est_group_curve - true_group_curve),
    geno_curve_r2 = r2_score(est_group_curve, true_group_curve),
    geno_sample_theta_rmse = rmse(est_theta - true_theta),
    geno_sample_theta_r2 = r2_score(est_theta, true_theta),
    geno_sample_curve_rmse = rmse(est_curve - true_curve),
    geno_sample_curve_r2 = r2_score(est_curve, true_curve),
    geno_A_bias = mean(theta_bias[, "A"], na.rm = TRUE),
    geno_um_bias = mean(theta_bias[, "um"], na.rm = TRUE),
    geno_lam_bias = mean(theta_bias[, "lam"], na.rm = TRUE),
    geno_A_abs_bias = mean(abs(theta_bias[, "A"]), na.rm = TRUE),
    geno_um_abs_bias = mean(abs(theta_bias[, "um"]), na.rm = TRUE),
    geno_lam_abs_bias = mean(abs(theta_bias[, "lam"]), na.rm = TRUE)
  )
}

benchmark_type1 <- function(n_rep = 5,
                            n = 80,
                            m = 150,
                            time = seq(1, 10),
                            models = "QK",
                            alpha = 0.05,
                            target_snr = 6,
                            seed = 1,
                            cores = 1,
                            ...) {
  rows <- list()
  row_id <- 1L
  for (rep in seq_len(n_rep)) {
    sim <- simulate_gompertz_qtl(
      n = n,
      m = m,
      time = time,
      qtl_effect = c(A = 0, um = 0, lam = 0),
      target_snr = target_snr,
      seed = seed + rep,
      ...
    )
    for (model in models) {
      res <- tryCatch({
        run <- run_simulation_once(sim, model = model, cores = cores)
        ev <- evaluate_scan_once(run$scan, qtl = NULL, alpha = alpha)
        cbind(rep = rep, model = model, ev)
      }, error = function(e) {
        data.frame(rep = rep, model = model, error = conditionMessage(e), check.names = FALSE)
      })
      rows[[row_id]] <- res
      row_id <- row_id + 1L
    }
  }
  do.call(rbind, rows)
}

benchmark_power <- function(n_rep = 5,
                            n = 80,
                            m = 150,
                            time = seq(1, 10),
                            effect_grid = list(c(A = 0.35, um = 0, lam = 0), c(A = 0.50, um = 0, lam = 0)),
                            models = "QK",
                            alpha = 0.05,
                            top_k = 10,
                            target_snr = 6,
                            seed = 1,
                            cores = 1,
                            genotype_fit = FALSE,
                            ...) {
  rows <- list()
  row_id <- 1L
  for (effect_id in seq_along(effect_grid)) {
    effect <- normalize_effect_vector(effect_grid[[effect_id]])
    for (rep in seq_len(n_rep)) {
      sim <- simulate_gompertz_qtl(
        n = n,
        m = m,
        time = time,
        qtl_effect = effect,
        target_snr = target_snr,
        seed = seed + effect_id * 10000 + rep,
        ...
      )
      for (model in models) {
        res <- tryCatch({
          run <- run_simulation_once(sim, model = model, cores = cores)
          ev <- evaluate_scan_once(
            run$scan,
            qtl = sim$qtl,
            alpha = alpha,
            top_k = top_k,
            effect = effect,
            sim = if (isTRUE(genotype_fit)) sim else NULL,
            genotype_fit = genotype_fit
          )
          cbind(rep = rep, effect_id = effect_id, effect_label = paste(names(effect), effect, collapse = ";"), model = model, ev)
        }, error = function(e) {
          data.frame(rep = rep, effect_id = effect_id, model = model, error = conditionMessage(e), check.names = FALSE)
        })
        rows[[row_id]] <- res
        row_id <- row_id + 1L
      }
    }
  }
  do.call(rbind, rows)
}

summarise_simulation <- function(results, group_vars = c("model", "effect_id")) {
  df <- as.data.frame(results)
  group_vars <- intersect(group_vars, colnames(df))
  if (!length(group_vars)) {
    group_vars <- ".all"
    df$.all <- "all"
  }
  split_df <- split(df, df[group_vars], drop = TRUE)
  out <- lapply(names(split_df), function(nm) {
    x <- split_df[[nm]]
    data.frame(
      group = nm,
      n_rep = nrow(x),
      mean_lambda_gc = mean(as.numeric(x$lambda_gc), na.rm = TRUE),
      false_positive_bonf = if ("fp_any_bonf" %in% names(x)) {
        mean(as.logical(x$fp_any_bonf), na.rm = TRUE)
      } else {
        mean(as.logical(x$any_bonf), na.rm = TRUE)
      },
      false_positive_nominal = if ("fp_any_nominal" %in% names(x)) {
        mean(as.logical(x$fp_any_nominal), na.rm = TRUE)
      } else NA_real_,
      mean_fp_count_bonf = if ("fp_count_bonf" %in% names(x)) mean(as.numeric(x$fp_count_bonf), na.rm = TRUE) else NA_real_,
      mean_fp_count_nominal = if ("fp_count_nominal" %in% names(x)) mean(as.numeric(x$fp_count_nominal), na.rm = TRUE) else NA_real_,
      mean_geno_theta_rmse = if ("geno_theta_rmse" %in% names(x)) mean(as.numeric(x$geno_theta_rmse), na.rm = TRUE) else NA_real_,
      mean_geno_theta_r2 = if ("geno_theta_r2" %in% names(x)) mean(as.numeric(x$geno_theta_r2), na.rm = TRUE) else NA_real_,
      mean_geno_curve_rmse = if ("geno_curve_rmse" %in% names(x)) mean(as.numeric(x$geno_curve_rmse), na.rm = TRUE) else NA_real_,
      mean_geno_curve_r2 = if ("geno_curve_r2" %in% names(x)) mean(as.numeric(x$geno_curve_r2), na.rm = TRUE) else NA_real_,
      mean_geno_sample_theta_rmse = if ("geno_sample_theta_rmse" %in% names(x)) mean(as.numeric(x$geno_sample_theta_rmse), na.rm = TRUE) else NA_real_,
      mean_geno_sample_theta_r2 = if ("geno_sample_theta_r2" %in% names(x)) mean(as.numeric(x$geno_sample_theta_r2), na.rm = TRUE) else NA_real_,
      mean_geno_sample_curve_rmse = if ("geno_sample_curve_rmse" %in% names(x)) mean(as.numeric(x$geno_sample_curve_rmse), na.rm = TRUE) else NA_real_,
      mean_geno_sample_curve_r2 = if ("geno_sample_curve_r2" %in% names(x)) mean(as.numeric(x$geno_sample_curve_r2), na.rm = TRUE) else NA_real_,
      mean_geno_A_abs_bias = if ("geno_A_abs_bias" %in% names(x)) mean(as.numeric(x$geno_A_abs_bias), na.rm = TRUE) else NA_real_,
      mean_geno_um_abs_bias = if ("geno_um_abs_bias" %in% names(x)) mean(as.numeric(x$geno_um_abs_bias), na.rm = TRUE) else NA_real_,
      mean_geno_lam_abs_bias = if ("geno_lam_abs_bias" %in% names(x)) mean(as.numeric(x$geno_lam_abs_bias), na.rm = TRUE) else NA_real_,
      power_bonf = if ("detected_bonf" %in% names(x)) mean(as.logical(x$detected_bonf), na.rm = TRUE) else NA_real_,
      power_nominal = if ("detected_nominal" %in% names(x)) mean(as.logical(x$detected_nominal), na.rm = TRUE) else NA_real_,
      power_topk = if ("detected_topk" %in% names(x)) mean(as.logical(x$detected_topk), na.rm = TRUE) else NA_real_,
      power_relaxed = if ("detected_relaxed" %in% names(x)) mean(as.logical(x$detected_relaxed), na.rm = TRUE) else NA_real_,
      median_qtl_rank = if ("qtl_rank" %in% names(x)) stats::median(as.numeric(x$qtl_rank), na.rm = TRUE) else NA_real_,
      check.names = FALSE
    )
  })
  do.call(rbind, out)
}

calibrate_gamma_from_snr <- function(mu, phi, target_snr = NULL, gamma = 0.05) {
  if (is.null(target_snr)) {
    S <- sad1_base(phi, nrow(mu))
    err_var <- gamma^2 * mean(diag(S))
    signal_var <- stats::var(as.vector(mu))
    return(list(gamma = gamma, observed_snr = signal_var / err_var))
  }

  S <- sad1_base(phi, nrow(mu))
  signal_var <- stats::var(as.vector(mu))
  if (!is.finite(signal_var) || signal_var <= 0) signal_var <- 1e-6
  gamma2 <- signal_var / (target_snr * mean(diag(S)))
  gamma <- sqrt(max(gamma2, 1e-10))
  list(gamma = gamma, observed_snr = target_snr)
}

simulate_residual_matrix <- function(n, Sigma) {
  n_time <- nrow(Sigma)
  L <- t(chol(Sigma + diag(1e-10, n_time)))
  vapply(seq_len(n), function(i) as.numeric(L %*% stats::rnorm(n_time)), numeric(n_time))
}

simulate_parameter_random_effects <- function(K, tau2) {
  n <- nrow(K)
  eig <- eigen(stabilize_kinship(K), symmetric = TRUE)
  values <- pmax(eig$values, 1e-8)
  base <- eig$vectors %*% diag(sqrt(values), nrow = n)
  U <- matrix(0, nrow = n, ncol = 3)
  colnames(U) <- c("A", "um", "lam")
  for (j in seq_len(3)) {
    U[, j] <- sqrt(max(tau2[j], 0)) * as.numeric(base %*% stats::rnorm(n))
  }
  U
}

normalize_effect_vector <- function(x) {
  out <- c(A = 0, um = 0, lam = 0)
  if (is.null(names(x))) {
    out[seq_along(x)] <- as.numeric(x)
  } else {
    nm <- names(x)
    nm[nm %in% c("UM", "Um", "uM")] <- "um"
    out[intersect(names(out), nm)] <- as.numeric(x[match(intersect(names(out), nm), nm)])
  }
  out
}

normalize_q_effect <- function(q_effect, Q) {
  if (is.null(Q) || ncol(Q) == 0) {
    return(matrix(0, nrow = 0, ncol = 3, dimnames = list(NULL, c("A", "um", "lam"))))
  }
  q_effect <- as.matrix(q_effect)
  if (ncol(q_effect) != 3 && nrow(q_effect) == 3) q_effect <- t(q_effect)
  if (nrow(q_effect) == 1 && ncol(Q) > 1) q_effect <- q_effect[rep(1, ncol(Q)), , drop = FALSE]
  if (nrow(q_effect) != ncol(Q) || ncol(q_effect) != 3) {
    stop("q_effect must be a ncol(Q) x 3 matrix.", call. = FALSE)
  }
  colnames(q_effect) <- c("A", "um", "lam")
  q_effect
}
