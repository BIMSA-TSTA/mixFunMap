# Deterministic validation of the manuscript three-parameter joint GxE Wald scan.

if (!requireNamespace("mixFunMap", quietly = TRUE)) {
  stop("Install mixFunMap before running this validation script.", call. = FALSE)
}

args <- commandArgs(trailingOnly = TRUE)
output_file <- if (length(args)) args[1] else
  file.path(tempdir(), "mixfunmap_joint_gxe_validation.rds")

set.seed(20260904)
n <- 12L
ids <- paste0("id", seq_len(n))
index <- 0:5
genotype <- rep(0:1, each = n / 2)
theta0 <- c(2, 0.7, 2.5, 2.6, 0.55, 3)
beta <- c(0.15, 0.03, 0.1, 0.28, 0.06, 0.25)
mean_fun <- mixFunMap:::make_logistic_joint_mean(theta0)
theta <- t(vapply(genotype, function(g) theta0 + g * beta, numeric(6L)))
pheno_joint <- sapply(seq_len(n), function(i) {
  mean_fun$mu(theta[i, ], c(index, index)) + stats::rnorm(12L, 0, 0.02)
})
colnames(pheno_joint) <- ids
K <- diag(n)
dimnames(K) <- list(ids, ids)
fit <- list(
  usable = TRUE,
  converged = TRUE,
  pheno_env1 = pheno_joint[seq_along(index), , drop = FALSE],
  pheno_env2 = pheno_joint[length(index) + seq_along(index), , drop = FALSE],
  pheno_joint = pheno_joint,
  index = index,
  t_joint = c(index, index),
  Q = NULL,
  K = K,
  include_intercept = TRUE,
  mean = mean_fun,
  theta = matrix(rep(theta0, n), n, 6L, byrow = TRUE,
                 dimnames = list(ids, mean_fun$par_names)),
  b_hat = theta0,
  u_hat = rep(0, n * 6L),
  Xfix = matrix(1, n, 1L, dimnames = list(ids, "Intercept")),
  phi = 0.4,
  gamma = c(0.05, 0.05),
  tau2 = rep(0.01, 6L),
  tau2_lower = rep(1e-6, 6L),
  tau2_upper = rep(50, 6L),
  resid_cov = list(
    kind = "sad1_shared_phi_separate_gamma",
    n_time_env = length(index), phi_upper = 0.999, fixed_phi = NULL,
    rho_upper = 0.95
  ),
  random_cov = list(kind = "diagonal"),
  damp_alpha = 0.5,
  sample_ids = ids
)
class(fit) <- c("mixfunmap_joint_fit", "mixfunmap_fit", "mixfunmap_null", "list")
geno <- rbind(marker1 = genotype, marker2 = rev(genotype))
colnames(geno) <- ids
scan_args <- list(
  fit = fit, geno = geno, test = "parameter_gxe",
  gxe_statistics = "wald", primary_gxe = "wald",
  max_outer_snp = 20L, tol_parameter = 0.1, tol_ml = 0.1,
  tol_curve = 0.1
)
serial <- do.call(mixFunMap::scan_mixfunmap, c(scan_args, list(cores = 1L)))
parallel <- do.call(mixFunMap::scan_mixfunmap, c(scan_args, list(cores = 2L)))

if (!isTRUE(all.equal(serial$beta, parallel$beta, tolerance = 1e-8))) {
  stop("Serial and PSOCK joint Wald results differ.", call. = FALSE)
}
if (!all(serial$beta[, "wald_valid"] == 1)) {
  stop("At least one validation marker did not produce a valid Wald result.", call. = FALSE)
}

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(
  list(
    package_version = as.character(utils::packageVersion("mixFunMap")),
    seed = 20260904L,
    test_spec = serial$test_spec,
    serial = serial$beta,
    parallel = parallel$beta,
    status = serial$status
  ),
  output_file,
  version = 3
)
cat("Joint GxE Wald validation written to", normalizePath(output_file), "\n")
