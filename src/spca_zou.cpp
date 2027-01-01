// Sparse PCA of Zou, Hastie and Tibshirani (2006), RcppEigen port of two
// implementations:
//
//  * spca_zou_cpp:  elasticnet::spca (Zou & Hastie, R package elasticnet 1.3,
//                   predictor type). Each sparse weight vector is an
//                   elastic-net (LARS-EN) fit with ridge lambda, stopped either
//                   at an l1 penalty or at a number of non-zero weights.
//                   SpaSM's spca.m (used by Camacho et al. as spca_zouhastie)
//                   implements the same algorithm.
//  * spca_zou_soft_cpp: spcaZou.m of the MEDA Toolbox v1.8 (Camacho et al.), the
//                   ridge = Inf case, where the elastic net reduces to soft
//                   thresholding of X'X a_k.
//
// X is passed by reference (Eigen::Map) and is never copied; X'X is never
// formed.

// [[Rcpp::depends(RcppEigen, RSpectra)]]
#include "lars_en.h"
#include "pev.h"
#include <vector>
#include <algorithm>
#include <limits>
#include <cmath>


// ---------------------------------------------------------------- exported

// [[Rcpp::export(.spca_zou_cpp)]]
Rcpp::List spca_zou_cpp(const Eigen::Map<Eigen::MatrixXd> X, int K,
                        const Eigen::Map<Eigen::VectorXd> para, double lambda,
                        bool varnum, int max_iter, double eps_conv,
                        int max_steps) {
  const double totvar = X.squaredNorm();
  MatrixXd alpha = right_sv(X, K);
  MatrixXd beta(X.cols(), K);
  for (int i = 0; i < K; ++i)
    beta.col(i) = solvebeta(X, X * alpha.col(i), lambda, para(i), varnum,
                            max_steps);
  MatrixXd temp = beta;
  normalize_cols(temp);
  int k = 0;
  double diff = 1.0;
  while (k < max_iter && diff > eps_conv) {
    ++k;
    MatrixXd XB = X * beta;
    alpha = polar(X.transpose() * XB);
    for (int i = 0; i < K; ++i)
      beta.col(i) = solvebeta(X, X * alpha.col(i), lambda, para(i), varnum,
                              max_steps);
    MatrixXd beta2 = beta;
    normalize_cols(beta2);
    diff = convcheck(beta2, temp);
    temp.swap(beta2);
  }
  normalize_cols(beta);
  // adjusted variance of Zou et al.: QR of the scores
  MatrixXd U = pev::scores(X,beta);
  VectorXd adjusted = pev::qr(U,totvar);
  // orthonormal loadings and PEV_pq of Camacho et al.
  MatrixXd Q = polar(X.transpose() * U);
  double pq;
  VectorXd pq_comp;
  pev::pq(X, beta, Q, totvar, pq, pq_comp);
  return Rcpp::List::create(Rcpp::Named("P") = beta, Rcpp::Named("Q") = Q,
                            Rcpp::Named("pev") = adjusted,
                            Rcpp::Named("pev_pq") = pq,
                            Rcpp::Named("pev_pq_comp") = pq_comp,
                            Rcpp::Named("iterations") = k,
                            Rcpp::Named("totvar") = totvar);
}

// [[Rcpp::export(.spca_zou_soft_cpp)]]
Rcpp::List spca_zou_soft_cpp(const Eigen::Map<Eigen::MatrixXd> X, int K,
                         const Eigen::Map<Eigen::VectorXd> stop, double tol,
                         int max_iter) {
  const int m = X.cols();
  const double totvar = X.squaredNorm();
  MatrixXd A = right_sv(X, K);
  MatrixXd B(m, K);
  std::vector<double> work(m);
  auto update_B = [&]() {
    for (int k = 0; k < K; ++k) {
      VectorXd AXX = X.transpose() * (X * A.col(k));
      double thr = stop(k);
      if (stop(k) < 0) {  // keep the -stop(k) largest |AXX|
        thr = 0.0;        // all of them when -stop(k) >= m
        if (-std::floor(stop(k)) < m) {
          // 0-based index of the (pos+1)-th largest
          const int pos = (int)(-std::floor(stop(k)));
          for (int i = 0; i < m; ++i) work[i] = std::abs(AXX(i));
          std::nth_element(work.begin(), work.begin() + pos, work.end(),
                           std::greater<double>());
          thr = work[pos];
        }
      }
      B.col(k) = AXX.array().sign() * (AXX.array().abs() - thr).max(0.0);
      double nb = B.col(k).norm();
      if (nb == 0.0) nb = 1.0;
      B.col(k) /= nb;
    }
  };
  update_B();
  int iter = 0;
  while (true) {
    MatrixXd XB = X * B;
    A = polar(X.transpose() * XB);
    MatrixXd Bold = B;
    update_B();
    ++iter;
    MatrixXd D = B - Bold;             // MATLAB norm(): largest singular value
    Eigen::SelfAdjointEigenSolver<MatrixXd> es(D.transpose() * D,
                                               Eigen::EigenvaluesOnly);
    const double nd = std::sqrt(std::max(0.0, es.eigenvalues().maxCoeff()));
    if (nd < tol || iter > max_iter) break;
  }
  double pq;
  VectorXd pq_comp;
  pev::pq(X, B, A, totvar, pq, pq_comp);
  return Rcpp::List::create(Rcpp::Named("P") = B, Rcpp::Named("Q") = A,
                            Rcpp::Named("pev_pq") = pq,
                            Rcpp::Named("pev_pq_comp") = pq_comp,
                            Rcpp::Named("iterations") = iter,
                            Rcpp::Named("totvar") = totvar);
}
