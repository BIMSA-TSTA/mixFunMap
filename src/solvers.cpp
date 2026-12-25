#include <RcppArmadillo.h>
#include <algorithm>
#include <cstdlib>
#include <cstring>

bool mixfunmap_joint_chol(double* x, int n);
bool mixfunmap_panel_chol(double* x, int n, int& info);
static bool use_joint_chol(const int p, const int dimension) {
  if (p != 6 || dimension < 512) return false;
  const char* flag = std::getenv("MIXFUNMAP_EIGEN_JOINT");
  return flag && std::strcmp(flag, "1") == 0;
}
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

static bool chol_compatible(arma::mat& R, const arma::mat& A) {
  if (A.n_rows >= 256 && A.n_rows <= 32000) {
    R = A;
    int info = 0;
    if (mixfunmap_panel_chol(R.memptr(), static_cast<int>(A.n_rows), info) && info == 0) {
      R = arma::trimatu(R);
      return true;
    }
  }
  return arma::chol(R, A);
}

struct CurveWorkspace {
  static arma::mat& spare() {
    static thread_local arma::mat buffer;
    return buffer;
  }
  arma::mat data;
  CurveWorkspace() { data.swap(spare()); }
  ~CurveWorkspace() {
    if (data.n_elem && data.n_elem <= 2u * 1024u * 1024u) data.swap(spare());
  }
};

struct HendersonSystem {
  arma::mat C;
  arma::vec rhs;
  arma::mat cholC;
  double yRinvy;
  double logdetR;
  double logdetGpar;
  bool ok;
  std::string error_message;
};

template <class BlockReader>
static HendersonSystem build_henderson_core(
    const BlockReader& read_block, const int fixed_dim,
    const arma::mat& Kinv,
    const arma::mat& Gpar_in,
    const arma::mat& Sigma_in,
    const double residual_jitter = 1e-8,
    const double fixed_jitter = 1e-10,
    const bool sparse_blocks = false,
    const arma::mat* Rinv_cache = nullptr,
    const double logdetSigma_cache = 0.0,
    const double sad_phi = 0.0,
    const double sad_gamma = 0.0,
    arma::mat* random_first = nullptr,
    arma::mat* reml_buffer = nullptr) {
  HendersonSystem out;
  out.ok = false;
  out.yRinvy = NA_REAL;
  out.logdetR = NA_REAL;

  const int n = static_cast<int>(Kinv.n_rows);
  const int p = static_cast<int>(Gpar_in.n_rows);
  const int n_time = static_cast<int>(Sigma_in.n_rows);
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
  if (!Gpar_in.is_finite() || !Kinv.is_finite() || !Sigma_in.is_finite()) {
    out.error_message = "henderson core: non-finite covariance input";
    return out;
  }

  arma::mat Ginv;
  if (!inv_logdet_sympd(Gpar_in, Ginv, out.logdetGpar)) {
    out.error_message = "henderson core: Gpar factorization failed";
    return out;
  }

  const bool band = sad_phi > 0.0 && sad_gamma > 0.0;
  const bool cached = !band && Rinv_cache && Rinv_cache->n_elem != 0;
  arma::vec ld, ls;
  arma::mat Rinv_local;
  double logdetSigma = NA_REAL;
  if (band) {
    ld.set_size(n_time);
    ls.set_size(n_time);
    const double g2 = sad_gamma * sad_gamma;
    ld[0] = std::sqrt(g2 + residual_jitter);
    for (int j = 1; j < n_time; ++j) {
      ls[j] = -residual_jitter * sad_phi / ld[j-1];
      ld[j] = std::sqrt(g2 + residual_jitter * (1.0 + sad_phi * sad_phi) -
                        ls[j] * ls[j]);
    }
    logdetSigma = 2.0 * arma::sum(arma::log(ld));
    if (!std::isfinite(logdetSigma)) {
      out.error_message = "henderson core: SAD factorization failed";
      return out;
    }
  } else if (cached) {
    if (Rinv_cache->n_rows != Sigma_in.n_rows || Rinv_cache->n_cols != Sigma_in.n_cols ||
        !Rinv_cache->is_finite() || !std::isfinite(logdetSigma_cache)) {
      out.error_message = "henderson core: invalid residual precision cache";
      return out;
    }
    logdetSigma = logdetSigma_cache;
  } else {
    arma::mat Sigma = 0.5 * (Sigma_in + Sigma_in.t());
    Sigma.diag() += residual_jitter;
    if (!inv_logdet_sympd(Sigma, Rinv_local, logdetSigma)) {
      out.error_message = "henderson core: Sigma factorization failed";
      return out;
    }
  }
  const arma::mat& Rinv = cached ? *Rinv_cache : Rinv_local;
  auto whiten = [&](arma::mat& A) {
    for (arma::uword c = 0; c < A.n_cols; ++c) {
      double* z = A.colptr(c);
      double prev = z[0];
      z[0] /= ld[0];
      for (int j = 1; j < n_time; ++j) {
        const double cur = z[j];
        z[j] = (cur - sad_phi * prev - ls[j] * z[j-1]) / ld[j];
        prev = cur;
      }
    }
  };

  if (random_first) {
    random_first->set_size(total_dim, total_dim);
    for (int j = 0; j < total_dim; ++j)
      std::fill_n(random_first->colptr(j), j + 1, 0.0);
    random_first->submat(u_dim, u_dim, total_dim-1, total_dim-1).zeros();
  } else {
    if (reml_buffer) out.C.swap(*reml_buffer);
    out.C.zeros(total_dim, total_dim);
  }
  out.rhs = arma::vec(total_dim, arma::fill::zeros);
  out.yRinvy = 0.0;
  out.logdetR = static_cast<double>(n) * logdetSigma;

  arma::mat Xi, Zi, wx, wz, xz, zx;
  arma::vec yi, wy;
  for (int i = 0; i < n; ++i) {
    const int c0 = i * p;
    const int c1 = c0 + p - 1;

    read_block(i, Xi, Zi, yi);
    if (band) {
      whiten(Xi);
      whiten(Zi);
      whiten(yi);
    } else {
      wx = Rinv * Xi;
      wz = Rinv * Zi;
      wy = Rinv * yi;
    }
    const arma::mat& RinvX = band ? Xi : wx;
    const arma::mat& RinvZ = band ? Zi : wz;
    const arma::vec& Rinvy = band ? yi : wy;

    if (random_first) {
      arma::mat& A = *random_first;
      A.submat(u_dim, u_dim, total_dim-1, total_dim-1) += Xi.t() * RinvX;
      xz = Xi.t() * RinvZ;
      zx = Zi.t() * RinvX;
      A.submat(c0, u_dim, c1, total_dim-1) = 0.5 * (zx + xz.t());
      A.submat(c0, c0, c1, c1) = Zi.t() * RinvZ;
      out.rhs.tail(fixed_dim) += Xi.t() * Rinvy;
      out.rhs.subvec(c0, c1) = Zi.t() * Rinvy;
      out.yRinvy += arma::dot(yi, Rinvy);
      continue;
    }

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

  if (random_first) {
    arma::mat& A = *random_first;
    const bool diagonal = Ginv.is_diagmat();
    for (int j = 0; j < n; ++j) {
      for (int a = 0; a < p; ++a) {
        const int col = j * p + a;
        double* dst = A.colptr(col);
        if (diagonal) {
          const double prior = Ginv(a, a);
          for (int i = 0; i < j; ++i)
            dst[i*p+a] = 0.5 * (Kinv(i,j) * prior + Kinv(j,i) * prior);
          dst[col] += Kinv(j,j) * prior;
          for (int row = j*p; row < col; ++row)
            dst[row] = 0.5 * (dst[row] + A(col,row));
        } else {
          for (int i = 0; i < j; ++i) {
            const double kij = Kinv(i,j), kji = Kinv(j,i);
            for (int b = 0; b < p; ++b)
              dst[i*p+b] = 0.5 * (kij * Ginv(b,a) + kji * Ginv(a,b));
          }
          for (int b = 0; b < a; ++b) {
            const int row = j*p+b;
            dst[row] = 0.5 * ((dst[row] + Kinv(j,j)*Ginv(b,a)) +
                              (A(col,row) + Kinv(j,j)*Ginv(a,b)));
          }
          dst[col] += Kinv(j,j) * Ginv(a,a);
        }
      }
    }
    for (int col = u_dim; col < total_dim; ++col) {
      A(col,col) += fixed_jitter;
      for (int row = u_dim; row < col; ++row)
        A(row,col) = 0.5 * (A(row,col) + A(col,row));
    }
    out.ok = true;
    return out;
  }

  const bool diagonal_reml = reml_buffer && Ginv.is_diagmat();
  if (diagonal_reml) {
    for (int j = 0; j < n; ++j) {
      for (int a = 0; a < p; ++a) {
        const int c = fixed_dim + j*p + a;
        const double g = Ginv(a,a);
        double* dst = out.C.colptr(c);
        for (int i = 0; i < j; ++i) {
          const int r = fixed_dim + i*p + a;
          const double v = 0.5 * (Kinv(i,j)*g + Kinv(j,i)*g);
          dst[r] = v;
          out.C(c,r) = v;
        }
        dst[c] += Kinv(j,j)*g;
      }
    }
  } else if (sparse_blocks && Ginv.is_diagmat()) {
    arma::vec scaled(n);
    for (int j = 0; j < n; ++j) {
      for (int a = 0; a < p; ++a) {
        scaled = Kinv.col(j) * Ginv(a, a);
        double* dst = out.C.colptr(fixed_dim + j * p + a) + fixed_dim + a;
        for (int i = 0; i < n; ++i) dst[i * p] += scaled[i];
      }
    }
  } else {
    out.C.submat(fixed_dim, fixed_dim,
                 total_dim - 1, total_dim - 1) += arma::kron(Kinv, Ginv);
  }
  out.C.submat(0, 0, fixed_dim - 1, fixed_dim - 1).diag() += fixed_jitter;
  if (diagonal_reml) {
    for (int j = 0; j < total_dim; ++j) {
      const int first = j < fixed_dim ? 0 : j - (j - fixed_dim) % p;
      for (int i = 0; i <= j; ++i) {
        if (i == fixed_dim && first > fixed_dim) i = first;
        const double v = 0.5 * (out.C(i,j) + out.C(j,i));
        out.C(i,j) = out.C(j,i) = v;
      }
    }
  } else if (sparse_blocks) {
    for (int j = 0; j < total_dim; ++j) {
      for (int i = 0; i <= j; ++i) {
        const double a = 0.5 * (out.C(i,j) + out.C(j,i));
        out.C(i,j) = a;
        out.C(j,i) = a;
      }
    }
  } else out.C = 0.5 * (out.C + out.C.t());

  bool factored = false;
  if (sparse_blocks && use_joint_chol(p, total_dim)) {
    out.cholC = out.C;
    factored = mixfunmap_joint_chol(out.cholC.memptr(), total_dim);
    if (factored) out.cholC = arma::trimatu(out.cholC);
  }
  if (reml_buffer && !use_joint_chol(p, total_dim)) {
    int info = 0;
    if (mixfunmap_panel_chol(out.C.memptr(), total_dim, info)) {
      if (info) { out.error_message = "henderson core: chol(C) failed"; return out; }
      out.cholC.swap(out.C);
      out.cholC = arma::trimatu(out.cholC);
      factored = true;
    }
  }
  if (!factored && !chol_compatible(out.cholC, out.C)) {
    out.error_message = "henderson core: chol(C) failed";
    return out;
  }
  out.ok = true;
  return out;
}

static HendersonSystem build_henderson_system_gpar(
    const arma::vec& y, const arma::mat& X, const arma::sp_mat& Z,
    const arma::mat& Kinv, const arma::mat& Gpar_in, const arma::mat& Sigma_in,
    const double residual_jitter = 1e-8, const double fixed_jitter = 1e-10,
    const bool sparse_blocks = false, const arma::mat* Rinv_cache = nullptr,
    const double logdetSigma_cache = 0.0, const double sad_phi = 0.0,
    const double sad_gamma = 0.0, arma::mat* reml_buffer = nullptr) {
  const arma::uword n = Kinv.n_rows, nt = Sigma_in.n_rows, p = Gpar_in.n_rows;
  if (X.n_rows != n * nt || y.n_elem != n * nt ||
      Z.n_rows != n * nt || Z.n_cols != n * p) {
    HendersonSystem out{};
    out.error_message = "henderson core: model-matrix dimension mismatch";
    return out;
  }
  arma::mat Zd;
  if (!sparse_blocks) Zd = arma::mat(Z);
  auto read = [&](arma::uword i, arma::mat& Xi, arma::mat& Zi, arma::vec& yi) {
    const arma::uword r0 = i * nt, r1 = r0 + nt - 1, c0 = i * p;
    Xi = X.rows(r0, r1);
    yi = y.subvec(r0, r1);
    if (sparse_blocks) {
      Zi.zeros(nt, p);
      for (arma::uword j = 0; j < p; ++j) {
        const auto end = Z.end_col(c0 + j);
        for (auto it = Z.begin_col(c0 + j); it != end; ++it) {
          const arma::uword row = it.row();
          if (row >= r0 && row <= r1) Zi(row - r0, j) = *it;
        }
      }
    } else {
      Zi = Zd.submat(r0, c0, r1, c0 + p - 1);
    }
  };
  return build_henderson_core(read, X.n_cols, Kinv, Gpar_in, Sigma_in,
                              residual_jitter, fixed_jitter, sparse_blocks,
                              Rinv_cache, logdetSigma_cache, sad_phi, sad_gamma,
                              nullptr, reml_buffer);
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

static double block_logdet_D(const arma::mat& Gpar, const double logdetGpar,
                             const arma::uword n, const double logdetK) {
  if (Gpar.is_diagmat()) {
    const arma::vec tau2 = Gpar.diag();
    return static_cast<double>(tau2.n_elem) * logdetK +
      static_cast<double>(n) * arma::sum(arma::log(tau2));
  }
  return static_cast<double>(Gpar.n_rows) * logdetK +
    static_cast<double>(n) * logdetGpar;
}

static double henderson_reml_value(const HendersonSystem& sys, const double logdetD) {
  arma::vec sol = arma::solve(
    arma::trimatu(sys.cholC),
    arma::solve(arma::trimatl(sys.cholC.t()), sys.rhs)
  );
  const double logdetC = 2.0 * arma::sum(arma::log(sys.cholC.diag()));
  const double quad = sys.yRinvy - arma::dot(sys.rhs, sol);
  const double out = 0.5 * (sys.logdetR + logdetD + logdetC + quad);
  return std::isfinite(out) ? out : 1e30;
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
    const double logdetD = static_cast<double>(tau2.n_elem) * logdetK +
      static_cast<double>(Kinv.n_rows) * arma::sum(arma::log(tau2));
    return henderson_reml_value(sys, logdetD);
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
    const double logdetD = static_cast<double>(Gpar.n_rows) * logdetK +
      static_cast<double>(Kinv.n_rows) * sys.logdetGpar;
    return henderson_reml_value(sys, logdetD);
  } catch (...) {
    return 1e30;
  }
}

// [[Rcpp::export]]
double reml_henderson_block_cpp(
    const arma::vec& y, const arma::mat& X, const arma::sp_mat& Z,
    const arma::mat& Kinv, const double logdetK, const arma::mat& Gpar,
    const arma::mat& Sigma, const double residual_jitter = 1e-8,
    const double fixed_jitter = 1e-10) {
  try {
    CurveWorkspace work;
    HendersonSystem sys = build_henderson_system_gpar(
      y, X, Z, Kinv, Gpar, Sigma, residual_jitter, fixed_jitter, true,
      nullptr, 0., 0., 0., &work.data
    );
    if (!sys.ok) return 1e30;
    const double value = henderson_reml_value(sys, block_logdet_D(
        Gpar, sys.logdetGpar, Kinv.n_rows, logdetK));
    work.data.swap(sys.C.n_elem ? sys.C : sys.cholC);
    return value;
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
List henderson_precision_cpp(const arma::mat& A) {
  arma::mat inverse;
  double logdet = NA_REAL;
  bool ok = false;
  try {
    ok = A.n_rows > 0 && A.n_rows == A.n_cols && A.is_finite() &&
      inv_logdet_sympd(A, inverse, logdet);
  } catch (const std::exception&) {
    ok = false;
  }
  if (!ok) {
    inverse.reset();
    logdet = NA_REAL;
  }
  return List::create(_["ok"] = ok, _["inverse"] = inverse, _["logdet"] = logdet);
}

struct CurveStepCheck {
  const arma::mat& theta;
  const arma::mat& Xfix;
  const arma::vec& time;
  const Rcpp::LogicalMatrix& active;
  double tol;
  double damp;

  bool needs_next_step(const arma::vec& b, const arma::vec& u) const {
    if (theta.n_cols != 3 || !std::isfinite(tol) || tol <= 0.0 ||
        !(damp > 0.0 && damp <= 1.0)) return false;
    arma::mat B(Xfix.n_cols, 3, arma::fill::zeros);
    arma::uword col = 0;
    for (arma::uword a = 0; a < B.n_cols; ++a) {
      for (arma::uword c = 0; c < B.n_rows; ++c) {
        if (active(c, a) == TRUE) B(c, a) = b[col++];
      }
    }
    arma::mat fixed = Xfix * B;
    const double lo = time.min(), hi = time.max();
    const double span = (hi > lo && std::isfinite(hi - lo)) ? hi - lo : 1.0;
    double change = 0.0, scale = 1.0;
    for (arma::uword i = 0; i < theta.n_rows; ++i) {
      for (arma::uword j = 0; j < 3; ++j) {
        const double old = theta(i, j);
        const double target = fixed(i, j) + u[3 * i + j];
        double value = (1.0 - damp) * old + damp * target;
        if (!std::isfinite(value)) return false;
        value = j < 2 ? std::max(value, 1e-4) :
          std::min(std::max(value, lo - 2 * span), hi + 2 * span);
        change = std::max(change, std::abs(value - old));
        scale = std::max(scale, std::max(std::abs(old), std::abs(target)));
      }
    }
    return change > tol + 1e-9 * scale;
  }
};

static List henderson_coefficients(const HendersonSystem& sys, const int fixed_dim,
                                  const double logdetD, const bool use_identity,
                                  const std::string& solver_name,
                                  const CurveStepCheck* step_check = nullptr) {
  const int total_dim = static_cast<int>(sys.C.n_rows);
  arma::vec sol = arma::solve(
    arma::trimatu(sys.cholC),
    arma::solve(arma::trimatl(sys.cholC.t()), sys.rhs)
  );
  arma::vec b_hat = sol.subvec(0, fixed_dim - 1);
  arma::vec u_hat = sol.subvec(fixed_dim, total_dim - 1);
  if (step_check && step_check->needs_next_step(b_hat, u_hat)) {
    return List::create(_["b_hat"] = b_hat, _["u_hat"] = u_hat, _["ok"] = true);
  }

  arma::mat E(total_dim, fixed_dim, arma::fill::zeros);
  E.submat(0, 0, fixed_dim - 1, fixed_dim - 1).eye();
  const arma::mat Y = arma::solve(arma::trimatl(sys.cholC.t()), E);
  arma::mat Vbeta;
  if (solver_name == "curve block solver" && total_dim > 4 * fixed_dim) {
    Vbeta = Y.t() * Y;
    if (!Vbeta.is_finite() || !(arma::rcond(Vbeta) > 1e-8)) Vbeta.reset();
  }
  if (Vbeta.is_empty()) {
    arma::mat Cinv_cols = arma::solve(arma::trimatu(sys.cholC), Y);
    Vbeta = Cinv_cols.rows(0, fixed_dim - 1);
  }
  Vbeta = 0.5 * (Vbeta + Vbeta.t());

  double logdetM = NA_REAL;
  if (use_identity && Vbeta.is_finite()) {
    arma::mat cholBeta;
    if (arma::chol(cholBeta, Vbeta) && arma::rcond(Vbeta) > 1e-10) {
      const double logdetC = 2.0 * arma::sum(arma::log(sys.cholC.diag()));
      logdetM = logdetC + 2.0 * arma::sum(arma::log(cholBeta.diag()));
    }
  }
  if (!std::isfinite(logdetM)) {
    arma::mat M = sys.C.submat(fixed_dim, fixed_dim, total_dim - 1, total_dim - 1);
    arma::mat cholM;
    if (!chol_compatible(cholM, M)) {
      stop(solver_name + ": chol(M) failed while computing profile ML");
    }
    logdetM = 2.0 * arma::sum(arma::log(cholM.diag()));
  }
  const double profile_quad = sys.yRinvy - arma::dot(sys.rhs, sol);
  const double ml_nll = 0.5 * (sys.logdetR + logdetD + logdetM + profile_quad);
  return List::create(
    _["b_hat"] = b_hat,
    _["u_hat"] = u_hat,
    _["Vbeta"] = Vbeta,
    _["ml_nll"] = ml_nll,
    _["ok"] = true
  );
}

// [[Rcpp::export]]
List solve_fixed_tau_cpp(const arma::vec& y, const arma::mat& X,
                         const arma::sp_mat& Z, const arma::mat& Kinv,
                         const double logdetK, const arma::vec& tau2,
                         const arma::mat& Sigma) {
  try {
    if (!std::isfinite(logdetK)) stop("Invalid kinship factor");
    HendersonSystem sys = build_henderson_system_gpar(
      y, X, Z, Kinv, arma::diagmat(tau2), Sigma, 1e-8, 1e-10, true
    );
    if (!sys.ok) stop(sys.error_message);
    const double logdetD = static_cast<double>(tau2.n_elem) * logdetK +
      static_cast<double>(Kinv.n_rows) * arma::sum(arma::log(tau2));
    return henderson_coefficients(sys, X.n_cols, logdetD, false, "henderson solver");
  } catch (const std::exception& ex) {
    return List::create(_["ok"] = false, _["error_message"] = std::string(ex.what()));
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
    const double logdetD = static_cast<double>(tau2.n_elem) * logdetK +
      static_cast<double>(K.n_rows) * arma::sum(arma::log(tau2));
    return henderson_coefficients(sys, X.n_cols, logdetD, false, "henderson solver");
  } catch (const std::exception& ex) {
    return List::create(_["ok"] = false, _["error_message"] = std::string(ex.what()));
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
    const double logdetD = static_cast<double>(Gpar.n_rows) * logdetK +
      static_cast<double>(K.n_rows) * logdetGpar;
    return henderson_coefficients(sys, X.n_cols, logdetD, false, "generalized Henderson solver");
  } catch (const std::exception& ex) {
    return List::create(_["ok"] = false, _["error_message"] = std::string(ex.what()));
  }
}

// [[Rcpp::export]]
List solve_henderson_cached_cpp(
    const arma::vec& y, const arma::mat& X, const arma::sp_mat& Z,
    const arma::mat& Kinv, const double logdetK, const arma::mat& Gpar,
    const arma::mat& Sigma, const arma::mat& Rinv_cache,
    const double logdetSigma_cache, const double sad_phi, const double sad_gamma,
    const double residual_jitter = 1e-8, const double fixed_jitter = 1e-10) {
  try {
    if (!std::isfinite(logdetK)) stop("henderson solver: invalid cached logdetK");
    if (!((sad_phi == 0.0 && sad_gamma == 0.0) ||
          (sad_phi > 0.0 && sad_gamma > 0.0 && std::isfinite(sad_phi) &&
           std::isfinite(sad_gamma)))) {
      stop("henderson solver: invalid SAD parameters");
    }
    HendersonSystem sys = build_henderson_system_gpar(
      y, X, Z, Kinv, Gpar, Sigma, residual_jitter, fixed_jitter,
      true, &Rinv_cache, logdetSigma_cache, sad_phi, sad_gamma
    );
    if (!sys.ok) stop(sys.error_message);
    const double logdetD = block_logdet_D(Gpar, sys.logdetGpar, Kinv.n_rows, logdetK);
    return henderson_coefficients(sys, X.n_cols, logdetD, true, "henderson solver");
  } catch (const std::exception& ex) {
    return List::create(_["ok"] = false, _["error_message"] = std::string(ex.what()));
  }
}

static bool random_first_coefficients(
    arma::mat& A, const HendersonSystem& sys, const int fixed_dim,
    const double logdetD, const CurveStepCheck* step_check, List& answer,
    const bool joint_factor) {
  const arma::uword k = A.n_rows - fixed_dim;
  char upper = 'U';
  arma::blas_int dim = static_cast<arma::blas_int>(A.n_rows);
  arma::blas_int f = fixed_dim, nrhs = 1, info = 0;
  const arma::vec original_diag = A.diag();
  if (!original_diag.is_finite() || original_diag.min() <= 0.0 ||
      !sys.rhs.is_finite() || !std::isfinite(sys.yRinvy)) return false;
  if (joint_factor) {
    if (!mixfunmap_joint_chol(A.memptr(), dim)) return false;
  } else {
    int status = 0;
    if (mixfunmap_panel_chol(A.memptr(), dim, status)) info = status;
    else arma::lapack::potrf(&upper, &dim, A.memptr(), &dim, &info);
  }
  if (info != 0) return false;
  for (arma::uword j = 0; j < A.n_rows; ++j) {
    const double d = A(j,j);
    if (!std::isfinite(d) || !(d*d > 1e-10 * original_diag[j])) return false;
  }
  arma::mat tail(fixed_dim, fixed_dim, arma::fill::zeros);
  for (int j = 0; j < fixed_dim; ++j)
    std::copy_n(A.colptr(k+j) + k, j+1, tail.colptr(j));
  arma::mat scaled = tail;
  for (int j = 0; j < fixed_dim; ++j) {
    const double norm = arma::norm(scaled.col(j), 2);
    if (!(norm > 0.0) || !std::isfinite(norm)) return false;
    scaled.col(j) /= norm;
  }
  const arma::mat corr = scaled.t() * scaled;
  if (!(arma::rcond(corr) > 1e-9)) return false;
  arma::vec solution = sys.rhs;
  arma::lapack::potrs(&upper, &dim, &nrhs, A.memptr(), &dim,
                      solution.memptr(), &dim, &info);
  if (info != 0 || !solution.is_finite()) return false;
  const arma::vec b = solution.tail(fixed_dim);
  const arma::vec u = solution.head(k);
  if (step_check && step_check->needs_next_step(b, u)) {
    answer = List::create(_["b_hat"]=b, _["u_hat"]=u,
                          _["ok"]=true, _["blocked"]=true);
    return true;
  }

  arma::lapack::potri(&upper, &f, tail.memptr(), &f, &info);
  if (info != 0) return false;
  const arma::mat Vbeta = arma::symmatu(tail);
  if (!Vbeta.is_finite() || !(arma::rcond(Vbeta) > 1e-13)) return false;
  const arma::vec pivots = A.diag();
  const double logdetM = 2.0 * arma::sum(arma::log(pivots.head(k)));
  const double quad = sys.yRinvy - arma::dot(sys.rhs, solution);
  const double ml = 0.5 * (sys.logdetR + logdetD + logdetM + quad);
  if (!std::isfinite(ml) || quad < 0.0) return false;
  answer = List::create(_["b_hat"]=b, _["u_hat"]=u, _["Vbeta"]=Vbeta,
                        _["ml_nll"]=ml, _["ok"]=true, _["blocked"]=true);
  return true;
}

template <class BlockReader>
static List solve_direct_curve_system(
    const BlockReader& read, const int h, const arma::mat& Kinv,
    const double logdetK, const arma::mat& G, const arma::mat& Sigma,
    const arma::mat& Ri, const double logdetSigma,
    const double sad_phi, const double sad_gamma,
    const CurveStepCheck* check, arma::mat& scratch) {
  const arma::uword k = Kinv.n_rows * G.n_rows;
  if (k >= 192 && k >= 4 * static_cast<arma::uword>(h)) {
    try {
      HendersonSystem trial = build_henderson_core(
        read, h, Kinv, G, Sigma, 1e-8, 1e-10, true,
        &Ri, logdetSigma, sad_phi, sad_gamma, &scratch
      );
      if (trial.ok) {
        List answer;
        const double ld = block_logdet_D(G, trial.logdetGpar, Kinv.n_rows, logdetK);
        if (random_first_coefficients(scratch, trial, h, ld, check, answer,
                                      use_joint_chol(G.n_rows, k+h)))
          return answer;
      }
    } catch (const std::exception&) {
    }
    scratch.reset();
  }
  HendersonSystem sys = build_henderson_core(
    read, h, Kinv, G, Sigma, 1e-8, 1e-10, true,
    &Ri, logdetSigma, sad_phi, sad_gamma
  );
  if (!sys.ok) stop(sys.error_message);
  const double ld = block_logdet_D(G, sys.logdetGpar, Kinv.n_rows, logdetK);
  List answer = henderson_coefficients(sys, h, ld, true, "curve block solver", check);
  answer["blocked"] = false;
  return answer;
}

// [[Rcpp::export]]
List solve_curve_blocks_cpp(
    const arma::mat& pheno, const arma::vec& time, const arma::mat& theta,
    const arma::mat& Xfix, const Rcpp::LogicalMatrix& active, const std::string& kind,
    const arma::mat& Kinv, const double logdetK, const arma::mat& Gpar,
    const arma::mat& Sigma, const arma::mat& Rinv_cache,
    const double logdetSigma_cache, const double sad_phi, const double sad_gamma,
    const bool coef_only, const double stop_tol, const double damp) {
  try {
    const bool joint = kind == "logistic_joint";
    const bool gompertz = kind == "gompertz";
    if (!joint && !gompertz && kind != "logistic") stop("Unsupported curve kind");
    const arma::uword n = pheno.n_cols, nt = pheno.n_rows, q = Xfix.n_cols;
    const arma::uword p = joint ? 6 : 3;
    if (n == 0 || nt == 0 || q == 0 || time.n_elem != nt ||
        theta.n_rows != n || theta.n_cols != p || Xfix.n_rows != n ||
        active.nrow() != static_cast<int>(q) || active.ncol() != static_cast<int>(p) ||
        Kinv.n_rows != n || Gpar.n_rows != p || Sigma.n_rows != nt ||
        !pheno.is_finite() || !theta.is_finite() || !time.is_finite() ||
        !Xfix.is_finite() || !std::isfinite(logdetK)) {
      stop("Invalid curve block dimensions or data");
    }
    if (!((sad_phi == 0.0 && sad_gamma == 0.0) ||
          (!joint && sad_phi > 0.0 && sad_gamma > 0.0 &&
           std::isfinite(sad_phi) && std::isfinite(sad_gamma)))) {
      stop("Invalid curve block SAD parameters");
    }
    const arma::uword len = joint ? nt / 2 : nt;
    if (joint) {
      if (nt % 2 != 0) stop("Joint curve requires paired time points");
      const double scale = std::max(1.0, arma::abs(time).max());
      for (arma::uword t = 0; t < len; ++t) {
        if (std::abs(time[t] - time[t + len]) > 1e-10 * scale)
          stop("Joint curve time schedules do not match");
      }
    }
    if (std::find(active.begin(), active.end(), NA_LOGICAL) != active.end())
      stop("Missing fixed-effect mask value");
    const arma::uword h = std::count(active.begin(), active.end(), TRUE);
    if (h == 0) stop("Empty fixed-effect mask");

    auto read = [&](arma::uword i, arma::mat& Xi, arma::mat& Zi, arma::vec& yi) {
      Xi.set_size(nt, h);
      Zi.zeros(nt, p);
      yi.set_size(nt);
      for (arma::uword env = 0; env < (joint ? 2u : 1u); ++env) {
        const arma::uword a = 3 * env;
        const double A = theta(i, a), k = theta(i, a + 1), t0 = theta(i, a + 2);
        for (arma::uword t = 0; t < len; ++t) {
          const arma::uword row = env * len + t;
          double mu, dA, dK, dT0;
          if (gompertz) {
            gompertz_eval_cpp(A, k, t0, time[t], mu, dA, dK, dT0);
          } else {
            const double amp = std::max(A, 1e-8), rate = std::max(k, 1e-8);
            const double dt = time[t] - t0;
            const double s = std::exp(std::min(60.0, std::max(-60.0, -rate * dt)));
            const double den = 1.0 + s;
            mu = amp / den;
            dA = 1.0 / den;
            dK = amp * s * dt / (den * den);
            dT0 = -amp * s * rate / (den * den);
          }
          Zi(row, a) = dA;
          Zi(row, a + 1) = dK;
          Zi(row, a + 2) = dT0;
          if (gompertz && h == p * q) {
            yi[row] = pheno(row, i) - mu + dA * A + dK * k + dT0 * t0;
          } else {
            const double linear = dA * A + dK * k + dT0 * t0;
            yi[row] = (pheno(row, i) - mu) + linear;
          }
        }
      }
      arma::uword col = 0;
      for (arma::uword a = 0; a < p; ++a) {
        for (arma::uword c = 0; c < q; ++c) {
          if (active(c, a) == TRUE) Xi.col(col++) = Zi.col(a) * Xfix(i, c);
        }
      }
    };
    auto independent = [len,nt](const arma::mat& S) {
      if (S.n_rows != nt || S.n_cols != nt) return false;
      for (arma::uword j=0; j<len; ++j)
        for (arma::uword i=len; i<nt; ++i)
          if (S(i,j)!=0.0 || S(j,i)!=0.0) return false;
      return true;
    };
    CurveWorkspace workspace;
    arma::mat& scratch = workspace.data;
    if (joint && h == p*q && Gpar.is_diagmat() && independent(Sigma) &&
        independent(Rinv_cache) && std::isfinite(logdetSigma_cache)) {
      const arma::uword f=3*q;
      arma::vec b(h), u(n*p);
      arma::mat V(h,h,arma::fill::zeros);
      double ml=0.5*n*logdetSigma_cache;
      bool blocked = true;
      for (arma::uword e=0; e<2; ++e) {
        const arma::uword row=e*len, end=row+len-1, col=e*f, a=3*e;
        const arma::mat G=Gpar.submat(a,a,a+2,a+2);
        const arma::mat S=Sigma.submat(row,row,end,end);
        const arma::mat Ri=Rinv_cache.submat(row,row,end,end);
        arma::mat X0,Z0;
        arma::vec y0;
        auto part = [&](arma::uword i, arma::mat& X, arma::mat& Z, arma::vec& y) {
          read(i,X0,Z0,y0);
          X=X0.submat(row,col,end,col+f-1);
          Z=Z0.submat(row,a,end,a+2);
          y=y0.subvec(row,end);
        };
        List sol=solve_direct_curve_system(part, f, Kinv, logdetK, G, S, Ri,
                                           0.0, 0.0, 0.0, nullptr, scratch);
        blocked = blocked && as<bool>(sol["blocked"]);
        b.subvec(col,col+f-1)=as<arma::vec>(sol["b_hat"]);
        V.submat(col,col,col+f-1,col+f-1)=as<arma::mat>(sol["Vbeta"]);
        const arma::vec ue=as<arma::vec>(sol["u_hat"]);
        for (arma::uword i=0;i<n;++i)
          u.subvec(i*p+a,i*p+a+2)=ue.subvec(i*3,i*3+2);
        ml+=as<double>(sol["ml_nll"]);
      }
      return List::create(_["b_hat"]=b,_["u_hat"]=u,_["Vbeta"]=V,
                          _["ml_nll"]=ml,_["ok"]=true,_["split"]=true,
                          _["blocked"]=blocked);
    }
    const CurveStepCheck check{theta, Xfix, time, active, stop_tol, damp};
    return solve_direct_curve_system(read, h, Kinv, logdetK, Gpar, Sigma,
                                     Rinv_cache, logdetSigma_cache, sad_phi, sad_gamma,
                                     coef_only && !joint ? &check : nullptr, scratch);
  } catch (const std::exception& ex) {
    return List::create(_["ok"] = false, _["error_message"] = std::string(ex.what()));
  }
}
