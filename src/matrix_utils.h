#ifndef SPCAMETHODS_MATRIX_UTILS_H
#define SPCAMETHODS_MATRIX_UTILS_H
#include "validators.h"

namespace spcamethods {
using View = Eigen::Map<Eigen::MatrixXd>;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Index;

// Write directly into a newly allocated R matrix. Never mutate mapped inputs.
inline View output(Rcpp::NumericMatrix& x) {
  return View(x.begin(), x.nrow(), x.ncol());
}

inline void sample(const View& x) {
  validate_data_mat(x);
  if (x.rows() < 2) Rcpp::stop("At least two observations are required");
}

// Center in blocks. Preserve zeros for exactly constant columns.
inline double mean(const View& x, Index j) {
  auto col = x.col(j);
  return (col.array() == col(0)).all() ? col(0) : col.mean();
}

inline void score(VectorXd& t, const View& X, const View& W, Index j) {
  t.setZero();
  for (Index k = 0; k < W.rows(); ++k)
    if (W(k,j) != 0) t.noalias() += W(k,j) * X.col(k);
}
}
Eigen::VectorXd pevQRC(const spcamethods::View& W, const spcamethods::View& X);
Eigen::VectorXd pevCovC(const spcamethods::View& W, const spcamethods::View& S);
#endif
