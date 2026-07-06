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

static arma::mat sympd_inv_jitter(arma::mat A, const double jitter = 1e-8) {
  A = 0.5 * (A + A.t());
  arma::mat out;
  bool ok = arma::inv_sympd(out, A);
  if (!ok) {
    A.diag() += jitter;
    ok = arma::inv_sympd(out, A);
  }
  if (!ok) {
    out = arma::pinv(A);
  }
  return out;
}

static inline void gompertz_eval_cpp(const double A_in,
                                     const double um_in,
                                     const double lam,
                                     const double time,
                                     double& mu,
                                     double& dA,
                                     double& dum,
                                     double& dlam) {
  double A = std::max(A_in, 1e-8);
  double um = std::max(um_in, 1e-8);
  double eta = (4.0 * um * (lam - time) / A) + 2.0;
  eta = std::min(std::max(eta, -60.0), 60.0);
  double s = std::exp(eta);
  double den = 1.0 + s;
  double den2 = den * den;

  mu = A / den;
  dA = 1.0 / den + (s / den2) * (4.0 * um * (lam - time) / A);
  dum = -(s / den2) * (4.0 * (lam - time));
  dlam = -(s / den2) * (4.0 * um);
}

// [[Rcpp::export]]
arma::mat gompertz_mu_matrix_cpp(const arma::mat& theta,
                                 const arma::vec& time) {
  int n = theta.n_rows;
  int n_time = time.n_elem;
  arma::mat mu(n_time, n, arma::fill::zeros);

  for (int i = 0; i < n; ++i) {
    double A = theta(i, 0);
    double um = theta(i, 1);
    double lam = theta(i, 2);
    for (int tt = 0; tt < n_time; ++tt) {
      double mu_val, dA, dum, dlam;
      gompertz_eval_cpp(A, um, lam, time[tt], mu_val, dA, dum, dlam);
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
    double um = theta(i, 1);
    double lam = theta(i, 2);

    for (int tt = 0; tt < n_time; ++tt) {
      double mu, dA, dum, dlam;
      gompertz_eval_cpp(A, um, lam, time[tt], mu, dA, dum, dlam);
      double jac[3] = {dA, dum, dlam};
      int row = i * n_time + tt;

      ytil[row] = pheno(tt, i) - mu + dA * A + dum * um + dlam * lam;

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

// [[Rcpp::export]]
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

    arma::mat G = arma::diagmat(tau2);
    arma::mat Kg = arma::kron(K, G);
    arma::vec resid = y - X * b_hat;
    arma::vec Vinv_resid = arma::solve(arma::trimatu(cholV), arma::solve(arma::trimatl(cholV.t()), resid));
    arma::vec u_hat = Kg * (Z.t() * Vinv_resid);

    return List::create(
      _["b_hat"] = b_hat,
      _["u_hat"] = u_hat,
      _["XtVinvX"] = XtVinvX,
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
List solve_lmm_henderson_cpp(const arma::vec& y,
                             const arma::mat& X,
                             const arma::sp_mat& Z,
                             const arma::mat& K,
                             const double phi,
                             const double gamma,
                             const arma::vec& tau2,
                             const int n_time,
                             const double jitter = 1e-8) {
  try {
    int n = K.n_rows;
    int p = tau2.n_elem;
    int fixed_dim = X.n_cols;
    int u_dim = n * p;
    int total_dim = fixed_dim + u_dim;

    if (static_cast<int>(X.n_rows) != n * n_time) stop("henderson solver: X row dimension mismatch");
    if (static_cast<int>(y.n_elem) != n * n_time) stop("henderson solver: y length mismatch");

    arma::mat Sigma = gamma * gamma * sad1_base_cpp(phi, n_time);
    arma::mat Rinv = sympd_inv_jitter(Sigma, jitter);

    arma::mat C(total_dim, total_dim, arma::fill::zeros);
    arma::vec rhs(total_dim, arma::fill::zeros);

    arma::mat Zd(Z);
    for (int i = 0; i < n; ++i) {
      int r0 = i * n_time;
      int r1 = r0 + n_time - 1;
      int c0 = i * p;
      int c1 = c0 + p - 1;

      arma::mat Xi = X.rows(r0, r1);
      arma::mat Zi = Zd.submat(r0, c0, r1, c1);
      arma::vec yi = y.subvec(r0, r1);

      arma::mat RinvX = Rinv * Xi;
      arma::mat RinvZ = Rinv * Zi;
      arma::vec Rinvy = Rinv * yi;

      C.submat(0, 0, fixed_dim - 1, fixed_dim - 1) += Xi.t() * RinvX;
      C.submat(0, fixed_dim + c0, fixed_dim - 1, fixed_dim + c1) += Xi.t() * RinvZ;
      C.submat(fixed_dim + c0, 0, fixed_dim + c1, fixed_dim - 1) += Zi.t() * RinvX;
      C.submat(fixed_dim + c0, fixed_dim + c0, fixed_dim + c1, fixed_dim + c1) += Zi.t() * RinvZ;

      rhs.subvec(0, fixed_dim - 1) += Xi.t() * Rinvy;
      rhs.subvec(fixed_dim + c0, fixed_dim + c1) += Zi.t() * Rinvy;
    }

    arma::mat Kinv = sympd_inv_jitter(K, jitter);
    arma::vec tau2_safe = tau2;
    for (arma::uword j = 0; j < tau2_safe.n_elem; ++j) {
      tau2_safe[j] = std::max(tau2_safe[j], 1e-10);
    }
    arma::mat Ginv = arma::diagmat(1.0 / tau2_safe);
    arma::mat Kg_inv = arma::kron(Kinv, Ginv);
    C.submat(fixed_dim, fixed_dim, total_dim - 1, total_dim - 1) += Kg_inv;

    C = 0.5 * (C + C.t());
    C.diag() += jitter;

    arma::mat cholC;
    bool chol_ok = arma::chol(cholC, C);
    if (!chol_ok) {
      C.diag() += 1e-6;
      chol_ok = arma::chol(cholC, C);
    }
    if (!chol_ok) stop("henderson solver: chol(MME) failed");

    arma::vec sol = arma::solve(arma::trimatu(cholC), arma::solve(arma::trimatl(cholC.t()), rhs));
    arma::vec b_hat = sol.subvec(0, fixed_dim - 1);
    arma::vec u_hat = sol.subvec(fixed_dim, total_dim - 1);

    // The fixed block alone is not the final beta covariance. Compute the
    // leading block of C^{-1} by solving against fixed-effect unit vectors.
    arma::mat E(total_dim, fixed_dim, arma::fill::zeros);
    E.submat(0, 0, fixed_dim - 1, fixed_dim - 1).eye();
    arma::mat Cinv_cols = arma::solve(arma::trimatu(cholC), arma::solve(arma::trimatl(cholC.t()), E));
    arma::mat Vbeta = Cinv_cols.rows(0, fixed_dim - 1);
    Vbeta = 0.5 * (Vbeta + Vbeta.t());

    return List::create(
      _["b_hat"] = b_hat,
      _["u_hat"] = u_hat,
      _["Vbeta"] = Vbeta,
      _["ok"] = true
    );
  } catch (std::exception& ex) {
    return List::create(
      _["ok"] = false,
      _["error_message"] = std::string(ex.what())
    );
  }
}
