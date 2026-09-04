#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

static arma::mat sad1_base_cpp(const double phi_in, const int n_time) {
  double phi = std::min(std::max(phi_in, 1e-4), 0.98);
  arma::mat S(n_time, n_time, arma::fill::zeros);
  for (int i = 0; i < n_time; ++i) {
    double idx = static_cast<double>(i + 1);
    S(i, i) = (1.0 - std::pow(phi, 2.0 * idx)) / (1.0 - phi * phi);
  }
  for (int i = 0; i < n_time - 1; ++i) {
    for (int r = i + 1; r < n_time; ++r) {
      S(r, i) = std::pow(phi, r - i) * S(i, i);
      S(i, r) = S(r, i);
    }
  }
  return S;
}

static bool inv_logdet_sympd(const arma::mat& A_in,
                             arma::mat& Ainv,
                             double& logdet) {
  arma::mat A = 0.5 * (A_in + A_in.t());
  arma::mat cholA;
  if (!arma::chol(cholA, A)) return false;
  if (arma::any(cholA.diag() <= 0.0)) return false;
  logdet = 2.0 * arma::sum(arma::log(cholA.diag()));
  arma::mat eyeA = arma::eye(A.n_rows, A.n_cols);
  Ainv = arma::solve(
    arma::trimatu(cholA),
    arma::solve(arma::trimatl(cholA.t()), eyeA)
  );
  Ainv = 0.5 * (Ainv + Ainv.t());
  return Ainv.is_finite() && std::isfinite(logdet);
}

struct HendersonSystem {
  arma::mat C;
  arma::vec rhs;
  arma::mat cholC;
  double yRinvy;
  double logdetR;
  bool ok;
  std::string error_message;
};

static HendersonSystem build_henderson_system_gpar(
    const arma::vec& y,
    const arma::mat& X,
    const arma::sp_mat& Z,
    const arma::mat& Kinv,
    const arma::mat& Gpar_in,
    const arma::mat& Sigma_in,
    const double residual_jitter = 1e-8,
    const double fixed_jitter = 1e-10) {
  HendersonSystem out;
  out.ok = false;
  out.yRinvy = NA_REAL;
  out.logdetR = NA_REAL;

  const int n = static_cast<int>(Kinv.n_rows);
  const int p = static_cast<int>(Gpar_in.n_rows);
  const int n_time = static_cast<int>(Sigma_in.n_rows);
  const int fixed_dim = static_cast<int>(X.n_cols);
  const int u_dim = n * p;
  const int total_dim = fixed_dim + u_dim;

  if (n <= 0 || p <= 0 || n_time <= 0 || fixed_dim <= 0) {
    out.error_message = "henderson core: invalid dimensions";
    return out;
  }
  if (Kinv.n_cols != Kinv.n_rows || Sigma_in.n_cols != Sigma_in.n_rows ||
      Gpar_in.n_cols != Gpar_in.n_rows) {
    out.error_message = "henderson core: Kinv, Gpar, and Sigma must be square";
    return out;
  }
  if (static_cast<int>(X.n_rows) != n * n_time ||
      static_cast<int>(y.n_elem) != n * n_time ||
      static_cast<int>(Z.n_rows) != n * n_time ||
      static_cast<int>(Z.n_cols) != u_dim) {
    out.error_message = "henderson core: model-matrix dimension mismatch";
    return out;
  }
  if (!Gpar_in.is_finite() || !Kinv.is_finite() || !Sigma_in.is_finite()) {
    out.error_message = "henderson core: non-finite covariance input";
    return out;
  }

  arma::mat Ginv;
  double logdetGpar = NA_REAL;
  if (!inv_logdet_sympd(Gpar_in, Ginv, logdetGpar)) {
    out.error_message = "henderson core: Gpar factorization failed";
    return out;
  }

  arma::mat Sigma = 0.5 * (Sigma_in + Sigma_in.t());
  Sigma.diag() += residual_jitter;
  arma::mat Rinv;
  double logdetSigma = NA_REAL;
  if (!inv_logdet_sympd(Sigma, Rinv, logdetSigma)) {
    out.error_message = "henderson core: Sigma factorization failed";
    return out;
  }

  out.C = arma::mat(total_dim, total_dim, arma::fill::zeros);
  out.rhs = arma::vec(total_dim, arma::fill::zeros);
  out.yRinvy = 0.0;
  out.logdetR = static_cast<double>(n) * logdetSigma;

  arma::mat Zd(Z);
  for (int i = 0; i < n; ++i) {
    const int r0 = i * n_time;
    const int r1 = r0 + n_time - 1;
    const int c0 = i * p;
    const int c1 = c0 + p - 1;

    arma::mat Xi = X.rows(r0, r1);
    arma::mat Zi = Zd.submat(r0, c0, r1, c1);
    arma::vec yi = y.subvec(r0, r1);
    arma::mat RinvX = Rinv * Xi;
    arma::mat RinvZ = Rinv * Zi;
    arma::vec Rinvy = Rinv * yi;

    out.C.submat(0, 0, fixed_dim - 1, fixed_dim - 1) += Xi.t() * RinvX;
    out.C.submat(0, fixed_dim + c0,
                 fixed_dim - 1, fixed_dim + c1) += Xi.t() * RinvZ;
    out.C.submat(fixed_dim + c0, 0,
                 fixed_dim + c1, fixed_dim - 1) += Zi.t() * RinvX;
    out.C.submat(fixed_dim + c0, fixed_dim + c0,
                 fixed_dim + c1, fixed_dim + c1) += Zi.t() * RinvZ;

    out.rhs.subvec(0, fixed_dim - 1) += Xi.t() * Rinvy;
    out.rhs.subvec(fixed_dim + c0, fixed_dim + c1) += Zi.t() * Rinvy;
    out.yRinvy += arma::dot(yi, Rinvy);
  }

  out.C.submat(fixed_dim, fixed_dim,
               total_dim - 1, total_dim - 1) += arma::kron(Kinv, Ginv);
  out.C.submat(0, 0, fixed_dim - 1, fixed_dim - 1).diag() += fixed_jitter;
  out.C = 0.5 * (out.C + out.C.t());

  if (!arma::chol(out.cholC, out.C)) {
    out.error_message = "henderson core: chol(C) failed";
    return out;
  }
  out.ok = true;
  return out;
}

static HendersonSystem build_henderson_system(
    const arma::vec& y,
    const arma::mat& X,
    const arma::sp_mat& Z,
    const arma::mat& Kinv,
    const arma::vec& tau2,
    const arma::mat& Sigma_in,
    const double residual_jitter = 1e-8,
    const double fixed_jitter = 1e-10) {
  return build_henderson_system_gpar(
    y, X, Z, Kinv, arma::diagmat(tau2), Sigma_in,
    residual_jitter, fixed_jitter
  );
}

static inline void gompertz_eval_cpp(const double A_in,
                                     const double k_in,
                                     const double t0,
                                     const double time,
                                     double& mu,
                                     double& dA,
                                     double& dK,
                                     double& dT0) {
  double A = std::max(A_in, 1e-8);
  double k = std::max(k_in, 1e-8);
  double eta = -k * (time - t0);
  eta = std::min(std::max(eta, -60.0), 60.0);
  double z = std::exp(eta);

  mu = A * std::exp(-z);
  dA = std::exp(-z);
  dK = mu * (time - t0) * z;
  dT0 = -mu * k * z;
}

// [[Rcpp::export]]
arma::mat gompertz_mu_matrix_cpp(const arma::mat& theta,
                                 const arma::vec& time) {
  int n = theta.n_rows;
  int n_time = time.n_elem;
  arma::mat mu(n_time, n, arma::fill::zeros);

  for (int i = 0; i < n; ++i) {
    double A = theta(i, 0);
    double k = theta(i, 1);
    double t0 = theta(i, 2);
    for (int tt = 0; tt < n_time; ++tt) {
      double mu_val, dA, dK, dT0;
      gompertz_eval_cpp(A, k, t0, time[tt], mu_val, dA, dK, dT0);
      mu(tt, i) = mu_val;
    }
  }

  return mu;
}

// [[Rcpp::export]]
List build_linearized_mats_cpp(const arma::mat& pheno,
                               const arma::vec& time,
                               const arma::mat& theta,
                               const arma::mat& Xfix) {
  int n_time = pheno.n_rows;
  int n = pheno.n_cols;
  int c_dim = Xfix.n_cols;
  int p = 3;

  if (static_cast<int>(theta.n_rows) != n || static_cast<int>(theta.n_cols) != p) {
    stop("build_linearized_mats_cpp: theta must be n x 3");
  }
  if (static_cast<int>(Xfix.n_rows) != n) {
    stop("build_linearized_mats_cpp: Xfix row dimension mismatch");
  }
  if (static_cast<int>(time.n_elem) != n_time) {
    stop("build_linearized_mats_cpp: time length mismatch");
  }

  arma::mat Xstar(n * n_time, c_dim * p, arma::fill::zeros);
  arma::vec ytil(n * n_time, arma::fill::zeros);
  arma::umat locs(2, n * n_time * p);
  arma::vec vals(n * n_time * p, arma::fill::zeros);

  arma::uword nz = 0;
  for (int i = 0; i < n; ++i) {
    double A = theta(i, 0);
    double k = theta(i, 1);
    double t0 = theta(i, 2);

    for (int tt = 0; tt < n_time; ++tt) {
      double mu, dA, dK, dT0;
      gompertz_eval_cpp(A, k, t0, time[tt], mu, dA, dK, dT0);
      double jac[3] = {dA, dK, dT0};
      int row = i * n_time + tt;

      ytil[row] = pheno(tt, i) - mu + dA * A + dK * k + dT0 * t0;

      for (int par = 0; par < p; ++par) {
        for (int cc = 0; cc < c_dim; ++cc) {
          Xstar(row, par * c_dim + cc) = jac[par] * Xfix(i, cc);
        }

        locs(0, nz) = row;
        locs(1, nz) = i * p + par;
        vals[nz] = jac[par];
        ++nz;
      }
    }
  }

  arma::sp_mat Zstar(locs, vals, n * n_time, n * p);

  return List::create(
    _["Xstar"] = Xstar,
    _["Zstar"] = Zstar,
    _["ytil"] = ytil
  );
}

arma::mat build_V_cpp(const arma::sp_mat& Z,
                      const arma::mat& K,
                      const arma::vec& tau2,
                      const arma::mat& Sigma) {
  arma::mat G = arma::diagmat(tau2);
  arma::mat Kg = arma::kron(K, G);
  arma::mat Zd(Z);
  arma::mat V1 = Zd * Kg * Zd.t();
  arma::mat V2 = arma::kron(arma::eye(K.n_rows, K.n_cols), Sigma);
  return V1 + V2;
}

// [[Rcpp::export]]
double reml_nll_dense_cpp(const arma::vec& var_vec,
                          const arma::vec& y,
                          const arma::mat& X,
                          const arma::sp_mat& Z,
                          const arma::mat& K,
                          const int n_time,
                          const int p,
                          const double jitter = 1e-8) {
  try {
    double phi = 1.0 / (1.0 + std::exp(-var_vec[0]));
    phi = std::min(std::max(phi, 1e-4), 0.98);
    double gamma = std::exp(var_vec[1]);
    arma::vec tau2 = arma::exp(var_vec.subvec(2, 1 + p));

    arma::mat Sigma = gamma * gamma * sad1_base_cpp(phi, n_time);
    arma::mat V = build_V_cpp(Z, K, tau2, Sigma);
    V.diag() += jitter;

    arma::mat cholV;
    bool chol_ok = arma::chol(cholV, V);
    if (!chol_ok) {
      V.diag() += 1e-6;
      chol_ok = arma::chol(cholV, V);
    }
    if (!chol_ok) return 1e30;

    arma::mat VinvX = arma::solve(arma::trimatu(cholV), arma::solve(arma::trimatl(cholV.t()), X));
    arma::vec Vinvy = arma::solve(arma::trimatu(cholV), arma::solve(arma::trimatl(cholV.t()), y));

    arma::mat XtVinvX = X.t() * VinvX;
    XtVinvX = 0.5 * (XtVinvX + XtVinvX.t());
    XtVinvX.diag() += 1e-10;

    arma::mat cholXt;
    bool chol_xt_ok = arma::chol(cholXt, XtVinvX);
    if (!chol_xt_ok) return 1e30;

    arma::vec beta_hat = arma::solve(arma::trimatu(cholXt), arma::solve(arma::trimatl(cholXt.t()), X.t() * Vinvy));
    arma::vec Py = Vinvy - VinvX * beta_hat;
    double logdetV = 2.0 * arma::sum(arma::log(cholV.diag()));
    double logdetXt = 2.0 * arma::sum(arma::log(cholXt.diag()));
    double quad = arma::dot(y, Py);

    double out = 0.5 * (logdetV + logdetXt + quad);
    if (!std::isfinite(out)) return 1e30;
    return out;
  } catch (...) {
    return 1e30;
  }
}

// [[Rcpp::export]]
double reml_nll_henderson_cpp(const arma::vec& y,
                              const arma::mat& X,
                              const arma::sp_mat& Z,
                              const arma::mat& Kinv,
                              const double logdetK,
                              const arma::vec& tau2,
                              const arma::mat& Sigma,
                              const double residual_jitter = 1e-8,
                              const double fixed_jitter = 1e-10) {
  try {
    HendersonSystem sys = build_henderson_system(
      y, X, Z, Kinv, tau2, Sigma, residual_jitter, fixed_jitter
    );
    if (!sys.ok) return 1e30;

    const int n = static_cast<int>(Kinv.n_rows);
    const int p = static_cast<int>(tau2.n_elem);
    arma::vec sol = arma::solve(
      arma::trimatu(sys.cholC),
      arma::solve(arma::trimatl(sys.cholC.t()), sys.rhs)
    );
    const double logdetD = static_cast<double>(p) * logdetK +
      static_cast<double>(n) * arma::sum(arma::log(tau2));
    const double logdetC = 2.0 * arma::sum(arma::log(sys.cholC.diag()));
    const double quad = sys.yRinvy - arma::dot(sys.rhs, sol);
    const double out = 0.5 * (sys.logdetR + logdetD + logdetC + quad);
    if (!std::isfinite(out)) return 1e30;
    return out;
  } catch (...) {
    return 1e30;
  }
}

// [[Rcpp::export]]
double reml_nll_henderson_gpar_cpp(const arma::vec& y,
                                   const arma::mat& X,
                                   const arma::sp_mat& Z,
                                   const arma::mat& Kinv,
                                   const double logdetK,
                                   const arma::mat& Gpar,
                                   const arma::mat& Sigma,
                                   const double residual_jitter = 1e-8,
                                   const double fixed_jitter = 1e-10) {
  try {
    HendersonSystem sys = build_henderson_system_gpar(
      y, X, Z, Kinv, Gpar, Sigma, residual_jitter, fixed_jitter
    );
    if (!sys.ok) return 1e30;

    arma::mat Gpar_inv;
    double logdetGpar = NA_REAL;
    if (!inv_logdet_sympd(Gpar, Gpar_inv, logdetGpar)) return 1e30;
    const int n = static_cast<int>(Kinv.n_rows);
    const int p = static_cast<int>(Gpar.n_rows);
    arma::vec sol = arma::solve(
      arma::trimatu(sys.cholC),
      arma::solve(arma::trimatl(sys.cholC.t()), sys.rhs)
    );
    const double logdetD = static_cast<double>(p) * logdetK +
      static_cast<double>(n) * logdetGpar;
    const double logdetC = 2.0 * arma::sum(arma::log(sys.cholC.diag()));
    const double quad = sys.yRinvy - arma::dot(sys.rhs, sol);
    const double out = 0.5 * (sys.logdetR + logdetD + logdetC + quad);
    if (!std::isfinite(out)) return 1e30;
    return out;
  } catch (...) {
    return 1e30;
  }
}

// [[Rcpp::export]]
List solve_lmm_dense_cpp(const arma::vec& y,
                         const arma::mat& X,
                         const arma::sp_mat& Z,
                         const arma::mat& K,
                         const double phi,
                         const double gamma,
                         const arma::vec& tau2,
                         const int n_time,
                         const double jitter = 1e-8) {
  try {
    arma::mat Sigma = gamma * gamma * sad1_base_cpp(phi, n_time);
    arma::mat V = build_V_cpp(Z, K, tau2, Sigma);
    V.diag() += jitter;

    arma::mat cholV;
    bool chol_ok = arma::chol(cholV, V);
    if (!chol_ok) {
      V.diag() += 1e-6;
      chol_ok = arma::chol(cholV, V);
    }
    if (!chol_ok) stop("dense solver: chol(V) failed");

    arma::mat VinvX = arma::solve(arma::trimatu(cholV), arma::solve(arma::trimatl(cholV.t()), X));
    arma::vec Vinvy = arma::solve(arma::trimatu(cholV), arma::solve(arma::trimatl(cholV.t()), y));

    arma::mat XtVinvX = X.t() * VinvX;
    XtVinvX = 0.5 * (XtVinvX + XtVinvX.t());
    XtVinvX.diag() += 1e-10;

    arma::vec rhs = X.t() * Vinvy;
    arma::vec b_hat = arma::solve(XtVinvX, rhs, arma::solve_opts::likely_sympd);
    const double logdetV = 2.0 * arma::sum(arma::log(cholV.diag()));
    const double profile_quad = arma::dot(y, Vinvy) - arma::dot(rhs, b_hat);
    const double ml_nll = 0.5 * (logdetV + profile_quad);

    arma::mat G = arma::diagmat(tau2);
    arma::mat Kg = arma::kron(K, G);
    arma::vec resid = y - X * b_hat;
    arma::vec Vinv_resid = arma::solve(arma::trimatu(cholV), arma::solve(arma::trimatl(cholV.t()), resid));
    arma::vec u_hat = Kg * (Z.t() * Vinv_resid);

    return List::create(
      _["b_hat"] = b_hat,
      _["u_hat"] = u_hat,
      _["XtVinvX"] = XtVinvX,
      _["ml_nll"] = ml_nll,
      _["ok"] = true
    );
  } catch (std::exception& ex) {
    return List::create(
      _["ok"] = false,
      _["error_message"] = std::string(ex.what())
    );
  }
}

// [[Rcpp::export]]
List solve_lmm_henderson_sigma_cpp(const arma::vec& y,
                                   const arma::mat& X,
                                   const arma::sp_mat& Z,
                                   const arma::mat& K,
                                   const arma::vec& tau2,
                                   const arma::mat& Sigma,
                                   const double residual_jitter = 1e-8,
                                   const double fixed_jitter = 1e-10) {
  try {
    arma::mat Kinv;
    double logdetK = NA_REAL;
    if (!inv_logdet_sympd(K, Kinv, logdetK)) {
      stop("henderson solver: chol(K) failed");
    }
    HendersonSystem sys = build_henderson_system(
      y, X, Z, Kinv, tau2, Sigma, residual_jitter, fixed_jitter
    );
    if (!sys.ok) stop(sys.error_message);

    const int fixed_dim = static_cast<int>(X.n_cols);
    const int total_dim = static_cast<int>(sys.C.n_rows);
    arma::vec sol = arma::solve(
      arma::trimatu(sys.cholC),
      arma::solve(arma::trimatl(sys.cholC.t()), sys.rhs)
    );
    arma::vec b_hat = sol.subvec(0, fixed_dim - 1);
    arma::vec u_hat = sol.subvec(fixed_dim, total_dim - 1);

    // The fixed block alone is not the final beta covariance. Compute the
    // leading block of C^{-1} by solving against fixed-effect unit vectors.
    arma::mat E(total_dim, fixed_dim, arma::fill::zeros);
    E.submat(0, 0, fixed_dim - 1, fixed_dim - 1).eye();
    arma::mat Cinv_cols = arma::solve(
      arma::trimatu(sys.cholC),
      arma::solve(arma::trimatl(sys.cholC.t()), E)
    );
    arma::mat Vbeta = Cinv_cols.rows(0, fixed_dim - 1);
    Vbeta = 0.5 * (Vbeta + Vbeta.t());

    // Profile ML for fixed covariance parameters. Unlike REML, this uses the
    // random-effect block M = Z'R^-1 Z + D^-1 rather than the full mixed-model
    // coefficient matrix C, so fixed-effect models can be compared by LRT.
    arma::mat M = sys.C.submat(
      fixed_dim, fixed_dim, total_dim - 1, total_dim - 1
    );
    arma::mat cholM;
    if (!arma::chol(cholM, M)) {
      stop("henderson solver: chol(M) failed while computing profile ML");
    }
    const int n = static_cast<int>(K.n_rows);
    const int p = static_cast<int>(tau2.n_elem);
    const double logdetD = static_cast<double>(p) * logdetK +
      static_cast<double>(n) * arma::sum(arma::log(tau2));
    const double logdetM = 2.0 * arma::sum(arma::log(cholM.diag()));
    const double profile_quad = sys.yRinvy - arma::dot(sys.rhs, sol);
    const double ml_nll = 0.5 * (
      sys.logdetR + logdetD + logdetM + profile_quad
    );

    return List::create(
      _["b_hat"] = b_hat,
      _["u_hat"] = u_hat,
      _["Vbeta"] = Vbeta,
      _["ml_nll"] = ml_nll,
      _["ok"] = true
    );
  } catch (std::exception& ex) {
    return List::create(
      _["ok"] = false,
      _["error_message"] = std::string(ex.what())
    );
  }
}

// [[Rcpp::export]]
List solve_lmm_henderson_gpar_sigma_cpp(
    const arma::vec& y,
    const arma::mat& X,
    const arma::sp_mat& Z,
    const arma::mat& K,
    const arma::mat& Gpar,
    const arma::mat& Sigma,
    const double residual_jitter = 1e-8,
    const double fixed_jitter = 1e-10) {
  try {
    arma::mat Kinv;
    double logdetK = NA_REAL;
    if (!inv_logdet_sympd(K, Kinv, logdetK)) {
      stop("generalized Henderson solver: chol(K) failed");
    }
    arma::mat Gpar_inv;
    double logdetGpar = NA_REAL;
    if (!inv_logdet_sympd(Gpar, Gpar_inv, logdetGpar)) {
      stop("generalized Henderson solver: chol(Gpar) failed");
    }
    HendersonSystem sys = build_henderson_system_gpar(
      y, X, Z, Kinv, Gpar, Sigma, residual_jitter, fixed_jitter
    );
    if (!sys.ok) stop(sys.error_message);

    const int fixed_dim = static_cast<int>(X.n_cols);
    const int total_dim = static_cast<int>(sys.C.n_rows);
    arma::vec sol = arma::solve(
      arma::trimatu(sys.cholC),
      arma::solve(arma::trimatl(sys.cholC.t()), sys.rhs)
    );
    arma::vec b_hat = sol.subvec(0, fixed_dim - 1);
    arma::vec u_hat = sol.subvec(fixed_dim, total_dim - 1);

    arma::mat E(total_dim, fixed_dim, arma::fill::zeros);
    E.submat(0, 0, fixed_dim - 1, fixed_dim - 1).eye();
    arma::mat Cinv_cols = arma::solve(
      arma::trimatu(sys.cholC),
      arma::solve(arma::trimatl(sys.cholC.t()), E)
    );
    arma::mat Vbeta = Cinv_cols.rows(0, fixed_dim - 1);
    Vbeta = 0.5 * (Vbeta + Vbeta.t());

    arma::mat M = sys.C.submat(
      fixed_dim, fixed_dim, total_dim - 1, total_dim - 1
    );
    arma::mat cholM;
    if (!arma::chol(cholM, M)) {
      stop("generalized Henderson solver: chol(M) failed while computing profile ML");
    }
    const int n = static_cast<int>(K.n_rows);
    const int p = static_cast<int>(Gpar.n_rows);
    const double logdetD = static_cast<double>(p) * logdetK +
      static_cast<double>(n) * logdetGpar;
    const double logdetM = 2.0 * arma::sum(arma::log(cholM.diag()));
    const double profile_quad = sys.yRinvy - arma::dot(sys.rhs, sol);
    const double ml_nll = 0.5 * (
      sys.logdetR + logdetD + logdetM + profile_quad
    );

    return List::create(
      _["b_hat"] = b_hat,
      _["u_hat"] = u_hat,
      _["Vbeta"] = Vbeta,
      _["ml_nll"] = ml_nll,
      _["ok"] = true
    );
  } catch (std::exception& ex) {
    return List::create(
      _["ok"] = false,
      _["error_message"] = std::string(ex.what())
    );
  }
}
