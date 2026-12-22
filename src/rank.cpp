// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>

// Numerical rank by column-pivoted Householder QR. Columns are first scaled to
// unit norm, so that, as in qr(), tol does not depend on their scales.
// X is read-only: one copy is made and decomposed in place.
// [[Rcpp::export]]
int dataRankC(const Rcpp::NumericMatrix& X, double tol=1e-7) {
  if (!X.nrow() || !X.ncol()) return 0;
  Eigen::MatrixXd A = Eigen::Map<const Eigen::MatrixXd>(X.begin(), X.nrow(),
                                                        X.ncol());
  for (int j = 0; j < A.cols(); ++j) {
    double nj = A.col(j).norm();
    if (nj > 0) A.col(j) /= nj;
  }
  Eigen::ColPivHouseholderQR<Eigen::Ref<Eigen::MatrixXd>> qr(A);
  qr.setThreshold(tol);
  return qr.rank();
}
