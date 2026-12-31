// [[Rcpp::depends(RcppEigen)]]

#include "matrix_utils.h"

using namespace Rcpp;
using namespace std;

using Eigen::MatrixXd;
using Eigen::VectorXd;
// [[Rcpp::export]]
double traceC(const Eigen::Map<Eigen::MatrixXd>& X) {
  if (X.rows() != X.cols()) stop("Expected a square matrix");
  return X.trace();
}

// [[Rcpp::export]]
Eigen::VectorXd colVarsC(const Eigen::Map<Eigen::MatrixXd>& X, bool center = true) {
  spcamethods::sample(X);
  VectorXd v(X.cols());
  for (int j = 0; j < X.cols(); ++j) {
    double mu = center ? spcamethods::mean(X,j) : 0;
    v(j) = (X.col(j).array() - mu).square().sum() / (X.rows()-1);
  }
  return v;
}

// [[Rcpp::export]]
NumericMatrix scaleC(const Eigen::Map<Eigen::MatrixXd>& X, bool center = true,
                     bool scale = true, Nullable<NumericVector> divisors = R_NilValue) {
  validate_data_mat(X);
  NumericMatrix ans(no_init(X.rows(), X.cols()));
  auto A = spcamethods::output(ans);
  NumericVector mu(X.cols()), sd(X.cols());
  if (divisors.isNotNull()) {
    sd = NumericVector(divisors);
    if (sd.size() != X.cols()) stop("Incorrect number of divisors");
  }
  for (int j = 0; j < X.cols(); ++j) {
    if (center) mu[j] = spcamethods::mean(X,j);
    A.col(j) = X.col(j).array() - mu[j];
    if (scale && divisors.isNull())
      sd[j] = sqrt(A.col(j).squaredNorm() / std::max<int>(1, X.rows()-1));
    if (scale || divisors.isNotNull()) A.col(j) /= sd[j];
  }
  if (center) ans.attr("scaled:center") = mu;
  if (scale && divisors.isNull()) ans.attr("scaled:scale") = sd;
  return ans;
}

// [[Rcpp::export]]
NumericMatrix corC(const Eigen::Map<Eigen::MatrixXd>& X, bool center = true,
                   bool scale = true) {
  spcamethods::sample(X);
  const int p = X.cols(), n = X.rows();
  NumericMatrix ans(p,p);
  auto S = spcamethods::output(ans);
  if (center) {
    Eigen::RowVectorXd mu(p);
    for (int j=0; j<p; ++j) mu(j) = spcamethods::mean(X,j);
    MatrixXd block(std::min(512,n),p);
    for (int i=0; i<n; i+=512) {
      int m = std::min(512,n-i);
      block.topRows(m) = X.middleRows(i,m).rowwise() - mu;
      S.selfadjointView<Eigen::Lower>().rankUpdate(block.topRows(m).transpose());
    }
  } else S.selfadjointView<Eigen::Lower>().rankUpdate(X.transpose());
  S.triangularView<Eigen::StrictlyUpper>() = S.transpose();
  S /= n-1;
  if (scale) {
    if ((S.diagonal().array() <= 0).any()) stop("Zero column variance");
    VectorXd sd = S.diagonal().array().sqrt();
    S.array().colwise() /= sd.array();
    S.array().rowwise() /= sd.transpose().array();
    S.diagonal().setOnes();
  }
  return ans;
}

// [[Rcpp::export]]
NumericMatrix crossCovC(const Eigen::Map<Eigen::MatrixXd>& X,
                        const Eigen::Map<Eigen::MatrixXd>& Y) {
  spcamethods::sample(X);
  validate_same_nrow(X,Y);
  int n = X.rows();
  NumericMatrix ans(X.cols(),Y.cols());
  auto C = spcamethods::output(ans);
  Eigen::RowVectorXd a(X.cols()), b(Y.cols());
  for (int j=0; j<X.cols(); ++j) a(j) = spcamethods::mean(X,j);
  for (int j=0; j<Y.cols(); ++j) b(j) = spcamethods::mean(Y,j);
  for (int i=0; i<n; i+=512) {
    int m = std::min(512,n-i);
    MatrixXd L = X.middleRows(i,m).rowwise()-a;
    MatrixXd R = Y.middleRows(i,m).rowwise()-b;
    C.noalias() += L.transpose()*R;
  }
  C /= n-1;
  return ans;
}

// [[Rcpp::export]]
NumericMatrix matMultC(const Eigen::Map<Eigen::MatrixXd>& A,
                       const Eigen::Map<Eigen::MatrixXd>& B,
                       bool transA = false, bool transB = false) {
  if ((transA ? A.rows() : A.cols()) != (transB ? B.cols() : B.rows()))
    stop("Non-conformable matrices");
  NumericMatrix ans(no_init(transA ? A.cols() : A.rows(), transB ? B.rows() : B.cols()));
  auto C = spcamethods::output(ans);
  if (transA && transB) C.noalias() = A.transpose()*B.transpose();
  else if (transA) C.noalias() = A.transpose()*B;
  else if (transB) C.noalias() = A*B.transpose();
  else C.noalias() = A*B;
  return ans;
}

// [[Rcpp::export]]
NumericMatrix make_scoresC(const Eigen::Map<Eigen::MatrixXd>& X,
                           const Eigen::Map<Eigen::MatrixXd>& W) {
  validate_mult_dims(X,W);
  NumericMatrix ans(no_init(X.rows(), W.cols()));
  auto T = spcamethods::output(ans);
  VectorXd t(X.rows());
  for (int j=0; j<W.cols(); ++j) {
    spcamethods::score(t,X,W,j);
    T.col(j) = t;
  }
  return ans;
}

// Apply a diagonal matrix without constructing it. For covariance matrices
// divide on both sides by the same vector of standard deviations.
// [[Rcpp::export]]
NumericMatrix rescaleC(const Eigen::Map<Eigen::MatrixXd>& X,
                       const Eigen::Map<Eigen::VectorXd>& v,
                       bool rows = false, bool divide = true, bool both = false) {
  if (v.size() != (rows ? X.rows() : X.cols()) || (both && X.rows()!=X.cols()))
    stop("Scale vector does not match the matrix");
  NumericMatrix ans(no_init(X.rows(),X.cols()));
  auto A = spcamethods::output(ans);
  for (int j=0; j<X.cols(); ++j)
    for (int i=0; i<X.rows(); ++i) {
      double d = both ? v(i)*v(j) : v(rows ? i : j);
      A(i,j) = divide ? X(i,j)/d : X(i,j)*d;
    }
  return ans;
}

// [[Rcpp::export]]
NumericMatrix groupCovC(IntegerVector group, NumericVector signs, NumericVector strength,
                        double between, double vaf) {
  int p = group.size();
  if (signs.size()!=p) stop("Invalid signs");
  NumericMatrix ans(no_init(p,p));
  for (int j=0; j<p; ++j) {
    if (group[j]<1 || group[j]>strength.size()) stop("Invalid group");
    double within = (1-between)*strength[group[j]-1];
    for (int i=0; i<p; ++i)
      ans(i,j) = vaf*signs[i]*signs[j]*(between + (group[i]==group[j] ? within : 0));
  }
  return ans;
}

// [[Rcpp::export]]
double normSqC(const Eigen::Map<Eigen::MatrixXd>& X) {
  return X.squaredNorm();
}

// [[Rcpp::export]]
bool symmetricC(const Eigen::Map<Eigen::MatrixXd>& X) {
  return X.rows()==X.cols() && X.size()>0 &&
    (X-X.transpose()).cwiseAbs().maxCoeff() <= 1e-8*std::max(1.,X.cwiseAbs().maxCoeff());
}

// [[Rcpp::export]]
bool sumCheckC(const Eigen::Map<Eigen::MatrixXd>& X, const Eigen::Map<Eigen::MatrixXd>& A,
               const Eigen::Map<Eigen::MatrixXd>& B, Nullable<NumericMatrix> cross = R_NilValue) {
  validate_same_nrow(X,A); validate_same_nrow(X,B);
  validate_same_ncol(X,A); validate_same_ncol(X,B);
  if (!X.size()) return false;
  double tol = 1e-8*std::max(1.,X.cwiseAbs().maxCoeff());
  if (cross.isNull()) return (X-A-B).cwiseAbs().maxCoeff() <= tol;
  NumericMatrix c(cross);
  if (X.rows()!=X.cols() || c.nrow()!=X.rows() || c.ncol()!=X.cols()) return false;
  auto C = spcamethods::output(c);
  return (X-A-B-C-C.transpose()).cwiseAbs().maxCoeff() <= tol;
}

// [[Rcpp::export]]
Eigen::VectorXd colNormC(const Eigen::Map<Eigen::MatrixXd>& X, bool maximum = false) {
  validate_data_mat(X);
  if (maximum) return X.cwiseAbs().colwise().maxCoeff().transpose();
  return X.colwise().norm().transpose();
}

// [[Rcpp::export]]
double innerC(const Eigen::Map<Eigen::MatrixXd>& X,
              const Eigen::Map<Eigen::MatrixXd>& Y) {
  validate_same_nrow(X,Y);
  validate_same_ncol(X,Y);
  return X.cwiseProduct(Y).sum();
}

// Check centered additivity without materializing three centered copies.
// [[Rcpp::export]]
bool centeredSumC(const Eigen::Map<Eigen::MatrixXd>& X,
                  const Eigen::Map<Eigen::MatrixXd>& Y,
                  const Eigen::Map<Eigen::MatrixXd>& N) {
  validate_data_mat(X);
  validate_same_nrow(X,Y); validate_same_ncol(X,Y);
  validate_same_nrow(X,N); validate_same_ncol(X,N);
  double error = 0, scale = 1;
  for (int j=0; j<X.cols(); ++j) {
    auto x = X.col(j).array() - spcamethods::mean(X,j);
    auto y = Y.col(j).array() - spcamethods::mean(Y,j);
    auto n = N.col(j).array() - spcamethods::mean(N,j);
    scale = std::max(scale, x.abs().maxCoeff());
    error = std::max(error, (x-y-n).abs().maxCoeff());
  }
  return error <= 1e-8*scale;
}
