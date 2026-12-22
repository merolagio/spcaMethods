#pragma once
#include <RcppEigen.h>
#include <Spectra/SymEigsSolver.h>
#include <functional>
#include <algorithm>
#include <cmath>

namespace spca_partial {
using Eigen::MatrixXd;
using Eigen::VectorXd;
struct Pairs { VectorXd values; MatrixXd vectors; };

// A symmetric product operator on the smaller side of the data matrix.
struct Operator {
  int n;
  std::function<void(const double*,double*)> apply;
  int rows() const { return n; }
  int cols() const { return n; }
  void perform_op(const double* x,double* y) { apply(x,y); }
};

template<class Dense>
inline Pairs solve(Operator& op, int k, Dense dense) {
  const int n=op.n;
  if (k<1 || k>n) Rcpp::stop("Invalid number of eigenpairs");
  if (n>=25 && 2*k<n) {
    Rcpp::checkUserInterrupt();
    try {
      int ncv=std::min(n,std::max(20,2*k+1));
      Spectra::SymEigsSolver<double,Spectra::LARGEST_ALGE,Operator>
        solver(&op,k,ncv);
      solver.init();
      int count=solver.compute(1000,1e-10,Spectra::LARGEST_ALGE);
      if (count==k && solver.info()==Spectra::SUCCESSFUL) {
        Pairs a{solver.eigenvalues(),solver.eigenvectors(k)};
        bool ok=a.values.allFinite() && a.vectors.allFinite();
        VectorXd y(n);
        for (int j=0;j<k && ok;++j) {
          op.perform_op(a.vectors.col(j).data(),y.data());
          ok=(y-a.values(j)*a.vectors.col(j)).norm() <=
             1e-8*std::max(1e-15,std::abs(a.values(0)));
        }
        if (ok) return a;
      }
    } catch (const std::runtime_error&) {}
    Rcpp::warning("Spectra failed to converge accurately; using dense Eigen");
  }
  Eigen::SelfAdjointEigenSolver<MatrixXd> es(dense());
  if (es.info()!=Eigen::Success) Rcpp::stop("Dense eigendecomposition failed");
  return {es.eigenvalues().tail(k).reverse(),
          es.eigenvectors().rightCols(k).rowwise().reverse()};
}

// For wide X use XX', otherwise X'X. No copy of X.
inline Pairs gram(const Eigen::Ref<const MatrixXd>& X, int k) {
  const bool wide=X.rows()<X.cols();
  const int n=std::min(X.rows(),X.cols());
  VectorXd tmp(std::max(X.rows(),X.cols()));
  Operator op{n,[&](const double* in,double* out) {
    Eigen::Map<const VectorXd> x(in,n);
    Eigen::Map<VectorXd> y(out,n);
    if(wide) {tmp.noalias()=X.transpose()*x; y.noalias()=X*tmp;}
    else {tmp.noalias()=X*x; y.noalias()=X.transpose()*tmp;}
  }};
  return solve(op,k,[&]() -> MatrixXd {
    if(wide) return X*X.transpose();
    return X.transpose()*X;
  });
}
inline Pairs symmetric(const MatrixXd& A) {
  int n=A.rows();
  Operator op{n,[&](const double* in,double* out) {
    Eigen::Map<const VectorXd> x(in,n);
    Eigen::Map<VectorXd> y(out,n);
    y.noalias()=A*x;
  }};
  return solve(op,1,[&]() -> const MatrixXd& {return A;});
}
}
