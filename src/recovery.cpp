// [[Rcpp::depends(RcppEigen)]]
#include "matrix_utils.h"

using Eigen::MatrixXd;
using Eigen::VectorXd;
using spcamethods::View;

namespace {
// Q = L B', so tr(Q' A Q) = tr((L' A L)(B' B)).
double recovered(const View& A, const MatrixXd& L, const MatrixXd& BB) {
  MatrixXd AL = A * L;
  return ((L.transpose()*AL).cwiseProduct(BB)).sum();
}
}

// [[Rcpp::export]]
Rcpp::NumericVector recoveryC(const Eigen::Map<Eigen::MatrixXd>& W,
                              const Eigen::Map<Eigen::MatrixXd>& S,
                              const Eigen::Map<Eigen::MatrixXd>& Psi,
                              const Eigen::Map<Eigen::MatrixXd>& Phi,
                              const Eigen::Map<Eigen::MatrixXd>& Total,
                              Rcpp::Nullable<Rcpp::NumericMatrix> cross = R_NilValue) {
  const int p = W.rows();
  if (!p || !W.cols()) Rcpp::stop("Empty weights");
  for (const View* A : {&S, &Psi, &Phi, &Total})
    if (A->rows()!=p || A->cols()!=p) Rcpp::stop("Incompatible covariance dimensions");

  MatrixXd SW = S*W;
  MatrixXd M = W.transpose()*SW;
  M = (0.5*(M + M.transpose())).eval();
  Eigen::LLT<MatrixXd> chol(M);
  const char* singular = "Component scores are dependent or numerically singular for S";
  if (chol.info()!=Eigen::Success || M.diagonal().minCoeff()<=0) Rcpp::stop("%s",singular);
  VectorXd sd = M.diagonal().array().sqrt();
  M.array().colwise() /= sd.array();
  M.array().rowwise() /= sd.transpose().array();
  Eigen::LLT<MatrixXd> check(M);
  if (check.info()!=Eigen::Success || check.rcond()<1e-12) Rcpp::stop("%s",singular);

  // L = W R^-1 for R'R = W'SW. No dense p-by-p projector is formed.
  MatrixXd L = chol.matrixL().solve(W.transpose()).transpose();
  MatrixXd B = S.transpose()*L;
  MatrixXd BB = B.transpose()*B;
  MatrixXd PL = Psi*L;
  MatrixXd H = L.transpose()*PL;
  double sig = H.cwiseProduct(BB).sum();
  double noise = recovered(Phi,L,BB);
  double total = recovered(Total,L,BB);
  double mixed = 0;
  if (cross.isNotNull()) {
    Rcpp::NumericMatrix c(cross);
    if (c.nrow()!=p || c.ncol()!=p) Rcpp::stop("Incompatible cross covariance");
    mixed = 2*recovered(spcamethods::output(c),L,BB);
  }

  // Q' Psi Q = B H B'. Compute residuals in blocks to avoid cancellation
  // near perfect recovery and avoid allocating a second copy of Psi.
  MatrixXd BH = B*H;
  double loss = 0;
  for (int i=0; i<p; i+=128) {
    Rcpp::checkUserInterrupt();
    int n = std::min(128,p-i);
    MatrixXd block = BH*B.middleRows(i,n).transpose();
    loss += (Psi.middleCols(i,n)-block).squaredNorm();
  }
  return Rcpp::NumericVector::create(sig,noise,mixed,total,
    std::sqrt(loss/Psi.squaredNorm()),recovered(S,L,BB)/S.trace());
}
