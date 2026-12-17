// [[Rcpp::depends(RcppEigen)]]
#include "matrix_utils.h"

#include <limits>

// Both wrappers use the positive semidefinite square root.
// [[Rcpp::export]]
Rcpp::NumericMatrix gramRootC(const Eigen::Map<Eigen::MatrixXd>& S) {
  validate_cov_mat(S, "gram", 1e-8, true, false);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(S);
  if (eig.info()!=Eigen::Success) Rcpp::stop("Gram eigendecomposition failed");
  Eigen::VectorXd d = eig.eigenvalues();
  const double tol = S.rows() * std::numeric_limits<double>::epsilon()
                     * d.cwiseAbs().maxCoeff();
  if (d.minCoeff() < -tol)
    Rcpp::stop("The Gram matrix is not positive semidefinite (minimum eigenvalue %.6g, tolerance %.6g)",
               d.minCoeff(), tol);
  d = d.cwiseMax(0.0).cwiseSqrt();
  Rcpp::NumericMatrix ans(S.rows(),S.cols());
  auto A = spcamethods::output(ans);
  // Accumulate in panels without allocating another square matrix.
  for (int i=0; i<S.cols(); i+=64) {
    int m = std::min<int>(64,S.cols()-i);
    auto V = eig.eigenvectors().middleCols(i,m);
    Eigen::MatrixXd B = V*d.segment(i,m).asDiagonal();
    A.noalias() += B*V.transpose();
  }
  return ans;
}

// [[Rcpp::export]]
Eigen::VectorXd symValuesC(const Eigen::Map<Eigen::MatrixXd>& S) {
  validate_cov_mat(S, "S", 1e-8, true, false);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(S, Eigen::EigenvaluesOnly);
  if (eig.info()!=Eigen::Success) Rcpp::stop("Eigenvalue calculation failed");
  return eig.eigenvalues().reverse();
}
