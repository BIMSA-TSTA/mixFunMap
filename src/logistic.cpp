#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]
Rcpp::List logistic_linearization_cpp(const arma::mat& pheno,
                                       const arma::vec& time,
                                       const arma::mat& theta,
                                       const arma::mat& Xfix,
                                       const Rcpp::LogicalMatrix& mask) {
  const arma::uword n = pheno.n_cols, nt = pheno.n_rows, q = Xfix.n_cols;
  if (time.n_elem != nt || theta.n_rows != n || theta.n_cols != 3 ||
      Xfix.n_rows != n || mask.nrow() != static_cast<int>(q) ||
      mask.ncol() != 3 || nt == 0 || n == 0)
    Rcpp::stop("Inconsistent logistic model dimensions");
  const arma::uword active = std::count(mask.begin(), mask.end(), TRUE);
  arma::mat X(n*nt, active);
  arma::vec y(n*nt);
  arma::umat locs(2, n*nt*3);
  arma::vec vals(n*nt*3);
  for (arma::uword i=0; i<n; ++i) {
    const double A=std::max(theta(i,0),1e-8), k=std::max(theta(i,1),1e-8);
    for (arma::uword t=0; t<nt; ++t) {
      const arma::uword row=i*nt+t;
      const double d=time[t]-theta(i,2);
      const double s=std::exp(std::min(60.,std::max(-60.,-k*d)));
      const double den=1.+s;
      const double jac[3]={1./den, A*s*d/(den*den), -A*s*k/(den*den)};
      double linear=0.;
      arma::uword col=0;
      for (arma::uword j=0; j<3; ++j) {
        linear += jac[j]*theta(i,j);
        for (arma::uword c=0; c<q; ++c)
          if (mask(c,j)==TRUE) X(row,col++)=jac[j]*Xfix(i,c);
        const arma::uword pos=(3*i+j)*nt+t;
        locs(0,pos)=row;
        locs(1,pos)=i*3+j;
        vals[pos]=jac[j];
      }
      y[row]=(pheno(t,i)-A/den)+linear;
    }
  }
  arma::sp_mat Z(locs,vals,n*nt,n*3,false,true);
  return Rcpp::List::create(Rcpp::_["Xstar"]=X, Rcpp::_["Zstar"]=Z,
                            Rcpp::_["ytil"]=y);
}

// [[Rcpp::export]]
Rcpp::List curve_progress_cpp(const arma::mat& theta, const arma::vec& time,
                              const std::string& kind, const arma::mat& last) {
  const bool joint = kind == "logistic_joint";
  const bool gompertz = kind == "gompertz";
  const arma::uword nt = time.n_elem, n = theta.n_rows;
  if ((!joint && !gompertz && kind != "logistic") || !nt ||
      theta.n_cols != (joint ? 6u : 3u) || (joint && nt % 2) ||
      !theta.is_finite() || !time.is_finite() ||
      (last.n_elem && (last.n_rows != nt || last.n_cols != n)))
    Rcpp::stop("Invalid input for trajectory progress");
  arma::mat mu(nt,n);
  arma::vec delta(n,arma::fill::zeros);
  const arma::uword len = joint ? nt/2 : nt;
  for (arma::uword i=0; i<n; ++i) {
    for (arma::uword off=0; off<nt; off+=len) {
      const arma::uword k0=off ? 3 : 0;
      const double A=std::max(theta(i,k0),1e-8);
      const double k=std::max(theta(i,k0+1),1e-8);
      for (arma::uword j=0; j<len; ++j) {
        const double eta=-k*(time[j]-theta(i,k0+2));
        const double z=std::exp(std::min(60.,std::max(-60.,eta)));
        const double value=gompertz ? A*std::exp(-z) : A/(1.+z);
        mu(off+j,i)=value;
        if (last.n_elem)
          delta[i]=std::max(delta[i],std::abs(value-last(off+j,i)));
      }
    }
  }
  return Rcpp::List::create(Rcpp::_["mu"]=mu,Rcpp::_["delta"]=delta);
}

// [[Rcpp::export]]
Rcpp::List joint_sad_precision_cpp(int nt, double phi, const arma::mat& env,
                                   double jitter = 1e-8) {
  arma::vec value;
  arma::mat U;
  if (nt < 1 || !(phi>0 && phi<=1.) || env.n_rows!=2 || env.n_cols!=2 ||
      !env.is_finite() || !env.is_symmetric() || !(jitter>=0) ||
      !arma::eig_sym(value,U,env) || value[0]<=1e-9*value[1] || value[0]<=0)
    return Rcpp::List::create(Rcpp::_["ok"]=false);
  arma::mat inv(2*nt,2*nt,arma::fill::zeros);
  double logdet=0.;
  for (int m=0; m<2; ++m) {
    arma::vec d(nt), s(nt,arma::fill::zeros);
    d[0]=std::sqrt(value[m]+jitter);
    for (int i=1; i<nt; ++i) {
      s[i]=-jitter*phi/d[i-1];
      d[i]=std::sqrt(value[m]+jitter*(1.+phi*phi)-s[i]*s[i]);
    }
    logdet+=2.*arma::sum(arma::log(d));
    arma::mat Q(nt,nt,arma::fill::eye);
    for (int j=0; j<nt; ++j) {
      if (j+1<nt) Q(j+1,j)=-phi;
      Q(0,j)/=d[0];
      for (int i=1; i<nt; ++i) Q(i,j)=(Q(i,j)-s[i]*Q(i-1,j))/d[i];
      Q(nt-1,j)/=d[nt-1];
      for (int i=nt-2; i>=0; --i) Q(i,j)=(Q(i,j)-s[i+1]*Q(i+1,j))/d[i];
      for (int i=0; i<nt-1; ++i) Q(i,j)-=phi*Q(i+1,j);
    }
    Q=0.5*(Q+Q.t());
    for (int a=0; a<2; ++a)
      for (int b=0; b<2; ++b)
        inv.submat(a*nt,b*nt,(a+1)*nt-1,(b+1)*nt-1)+=(U(a,m)*U(b,m))*Q;
  }
  return Rcpp::List::create(Rcpp::_["ok"]=inv.is_finite() && std::isfinite(logdet),
                            Rcpp::_["inverse"]=inv,Rcpp::_["logdet"]=logdet);
}
