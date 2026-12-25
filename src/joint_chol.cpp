#define EIGEN_DONT_PARALLELIZE
#include <Eigen/Core>
#include <Eigen/Cholesky>

bool mixfunmap_joint_chol(double* x, int n) {
  Eigen::Map<Eigen::MatrixXd> a(x, n, n);
  Eigen::LLT<Eigen::Ref<Eigen::MatrixXd>, Eigen::Upper> llt(a);
  return llt.info() == Eigen::Success;
}
