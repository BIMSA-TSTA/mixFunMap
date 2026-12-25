#define EIGEN_DONT_PARALLELIZE
#include <Rcpp.h>
#include <Eigen/Core>
#include <Eigen/Cholesky>

namespace {
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Map;
using Eigen::Lower;
using Eigen::Upper;

void inverse_lower(Eigen::Ref<MatrixXd> a) {
  const int m = a.rows();
  if (m <= 64) {
    MatrixXd eye = MatrixXd::Identity(m,m);
    a.triangularView<Lower>().solveInPlace(eye);
    a = eye;
    return;
  }
  const int k = (m / 16) * 8, r = m - k;
  auto left = a.topLeftCorner(k,k);
  auto right = a.bottomRightCorner(r,r);
  auto off = a.bottomLeftCorner(r,k);
  inverse_lower(left);
  MatrixXd v = -(off * left.triangularView<Lower>());
  right.triangularView<Lower>().solveInPlace(v);
  off = v;
  inverse_lower(right);
}
}

// [[Rcpp::export(rng = false)]]
Rcpp::List full_reml_score_cpp(Rcpp::NumericVector y, Rcpp::NumericMatrix X,
                               Rcpp::NumericMatrix J, Rcpp::NumericMatrix Kinv,
                               double logdetK, Rcpp::NumericMatrix L,
                               Rcpp::NumericMatrix Sigma) {
  const int n = Kinv.nrow(), nt = Sigma.nrow(), p = L.nrow(), q = X.ncol();
  if (n < 1 || nt < 1 || p < 1 || q < 1 || n != Kinv.ncol() ||
      nt != Sigma.ncol() || p != L.ncol() || y.size() != n*nt ||
      X.nrow() != n*nt || J.nrow() != n*nt || J.ncol() != p)
    Rcpp::stop("Inconsistent dimensions for unstructured REML score.");
  const int N = n*p + q;
  const Map<const MatrixXd> x(X.begin(),n*nt,q), j(J.begin(),n*nt,p),
    k(Kinv.begin(),n,n), ell(L.begin(),p,p), sigma(Sigma.begin(),nt,nt);
  const Map<const VectorXd> yt(y.begin(),n*nt);
  MatrixXd R = sigma;
  R.diagonal().array() += 1e-8;
  Eigen::LLT<MatrixXd> cholR(R);
  if (cholR.info() != Eigen::Success) Rcpp::stop("Residual factorization failed.");
  const MatrixXd W = cholR.solve(MatrixXd::Identity(nt,nt));
  const double logR = 2.0 * cholR.matrixLLT().diagonal().array().log().sum();
  MatrixXd A = MatrixXd::Zero(N,N);
  VectorXd rhs = VectorXd::Zero(N);
  double yWy = 0.0;
  for (int i=0;i<n;++i) for (int l=0;l<=i;++l)
    A.block(i*p,l*p,p,p).diagonal().setConstant(k(i,l));
  A.bottomRightCorner(q,q).diagonal().setConstant(1e-10);
  for (int i=0;i<n;++i) {
    const int t=i*nt, b=i*p;
    const auto Xi = x.middleRows(t,nt);
    const auto yi = yt.segment(t,nt);
    const MatrixXd Z = j.middleRows(t,nt)*ell, WZ = W*Z, WX = W*Xi;
    const VectorXd Wy = W*yi;
    A.block(b,b,p,p).noalias() += Z.transpose()*WZ;
    A.block(n*p,b,q,p).noalias() = Xi.transpose()*WZ;
    A.bottomRightCorner(q,q).noalias() += Xi.transpose()*WX;
    rhs.segment(b,p).noalias() = Z.transpose()*Wy;
    rhs.tail(q).noalias() += Xi.transpose()*Wy;
    yWy += yi.dot(Wy);
  }
  Eigen::LLT<Eigen::Ref<MatrixXd>,Lower> factor(A);
  if (factor.info() != Eigen::Success) Rcpp::stop("Unstructured REML factorization failed.");
  const VectorXd sol = factor.solve(rhs);
  const double logC = 2.0*A.diagonal().array().log().sum();
  const double val = .5*(n*logR + p*logdetK + logC + yWy - rhs.dot(sol));
  if (!std::isfinite(val) || !sol.allFinite()) Rcpp::stop("Non-finite REML solution.");

  inverse_lower(A);
  A.triangularView<Eigen::StrictlyUpper>().setZero();
  const auto B = A.bottomRightCorner(q,q);
  const MatrixXd Vbb = B.transpose()*B;
  MatrixXd sL = MatrixXd::Zero(p,p), scatter = MatrixXd::Zero(nt,nt);
  for (int i=0;i<n;++i) {
    const int t=i*nt,b=i*p;
    const auto Ji = j.middleRows(t,nt);
    const auto Xi = x.middleRows(t,nt);
    const auto ai = sol.segment(b,p);
    const auto Bi = A.block(b,b,N-b,p);
    const MatrixXd Vaa = Bi.transpose()*Bi;
    const MatrixXd Vba = B.transpose()*A.block(n*p,b,q,p);
    const MatrixXd Z = Ji*ell;
    const VectorXd eps = yt.segment(t,nt) - Xi*sol.tail(q) - Z*ai;
    MatrixXd E = Xi*Vba + Z*Vaa;
    E.noalias() -= eps*ai.transpose();
    sL.noalias() += Ji.transpose()*(W*E);
    scatter.noalias() += eps*eps.transpose();
    scatter.noalias() += (Xi*Vbb+Z*Vba.transpose())*Xi.transpose();
    scatter.noalias() += (Xi*Vba+Z*Vaa)*Z.transpose();
  }
  const MatrixXd sR = .5*(n*W - W*scatter*W);
  if (!sL.allFinite() || !sR.allFinite()) Rcpp::stop("Non-finite REML score.");
  Rcpp::NumericMatrix dl(p,p), dr(nt,nt);
  std::copy(sL.data(),sL.data()+sL.size(),dl.begin());
  std::copy(sR.data(),sR.data()+sR.size(),dr.begin());
  return Rcpp::List::create(Rcpp::_["value"]=val,Rcpp::_["dL"]=dl,Rcpp::_["dR"]=dr);
}
