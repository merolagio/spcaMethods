#pragma once
// Small dense helpers shared by the Zou and GPower code.
#include <RcppEigen.h>

// polar factor U V' of the thin SVD of G (p x m, m small)
inline Eigen::MatrixXd polar(const Eigen::MatrixXd& G) {
  Eigen::JacobiSVD<Eigen::MatrixXd> svd(G, Eigen::ComputeThinU |
                                           Eigen::ComputeThinV);
  return svd.matrixU() * svd.matrixV().transpose();
}

// columns scaled to unit norm, zero columns left at zero
inline void normalize_cols(Eigen::MatrixXd& B) {
  for (Eigen::Index j = 0; j < B.cols(); ++j) {
    double nb = B.col(j).norm();
    if (nb > 0) B.col(j) /= nb;
  }
}
