// [[Rcpp::depends(RcppEigen)]]
#include "pev.h"
#include "matrix_utils.h"
#include <limits>
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Rcpp::stop;

namespace pev {
static void check_total(double x) {
  if (!(x > 0) || !std::isfinite(x)) stop("Expected positive finite total variance");
}

// Never form X'X. Accumulate just the active columns for sparse weights.
MatrixXd scores(Mat X, Mat W) {
  if (X.cols()!=W.rows()) stop("Incompatible X and W dimensions");
  if ((W.array()!=0).count()>W.size()/4) return X*W;
  MatrixXd T=MatrixXd::Zero(X.rows(),W.cols());
  for (Eigen::Index j=0;j<W.cols();++j)
    for (Eigen::Index i=0;i<W.rows();++i)
      if (W(i,j)!=0) T.col(j).noalias() += W(i,j)*X.col(i);
  return T;
}

VectorXd raw(Mat T, double total) {
  check_total(total);
  return T.colwise().squaredNorm().transpose()/total;
}

// Ordered QR with reorthogonalisation. A dependent column contributes zero
// and consumes no basis direction. Pivoting would change the allocations.
static MatrixXd basis(Mat A, VectorXd& norm2) {
  MatrixXd Q=MatrixXd::Zero(A.rows(),A.cols());
  norm2.setZero(A.cols());
  const double tol=std::numeric_limits<double>::epsilon()*std::max(A.rows(),A.cols());
  for (Eigen::Index j=0;j<A.cols();++j) {
    VectorXd a=A.col(j);
    double size=a.norm();
    if (!std::isfinite(size)) stop("Non-finite component");
    for (int pass=0;pass<2;++pass)
      for (Eigen::Index i=0;i<j;++i)
        if(norm2(i)>0) a.noalias()-=Q.col(i).dot(a)*Q.col(i);
    double n=a.norm();
    if(n>tol*size) { Q.col(j)=a/n; norm2(j)=n*n; }
  }
  return Q;
}

VectorXd qr(Mat T, double total) {
  check_total(total);
  VectorXd norm2;
  basis(T,norm2);
  return norm2/total;
}

VectorXd weights(Mat X, Mat W, double total) {
  VectorXd norm2;
  MatrixXd Q=basis(W,norm2);
  return raw(scores(X,Q),total);
}

VectorXd cumulative(VectorXd x) {
  for(Eigen::Index i=1;i<x.size();++i) x(i)+=x(i-1);
  return x;
}

double cpev_qr(Mat X, Mat W, double total) {
  return qr(scores(X,W),total).sum();
}
double cpev_weights(Mat X, Mat W, double total) {
  return weights(X,W,total).sum();
}

// PEV of the model X ~ X P (Q'P)^+ Q' (Camacho et al. 2025, eq. 21), total
// and per component, without forming the n x m reconstruction (Q'Q = I)
void pq(Mat X, Mat P, Mat Q,
                   double totvar, double& total, VectorXd& comp) {
  MatrixXd QtP = Q.transpose() * P;
  MatrixXd M = QtP.completeOrthogonalDecomposition().pseudoInverse();
  MatrixXd T = scores(X,P) * M;            // X W with W = P (Q'P)^+
  MatrixXd XQ = X * Q;
  double cross = (T.cwiseProduct(XQ)).sum();
  total = 1.0 - (totvar - 2.0 * cross + T.squaredNorm()) / totvar;
  comp = raw(T,totvar);
}


// Covariance-only ordered QR via the score Gram matrix. Retain the column
// order and skip null directions. No p by p reconstruction is allocated.
static VectorXd cov_qr(Mat G) {
  MatrixXd L=MatrixXd::Zero(G.rows(),G.cols());
  VectorXd out=VectorXd::Zero(G.cols());
  const double tol=64*std::numeric_limits<double>::epsilon()*G.cols();
  for(Eigen::Index i=0;i<G.cols();++i) {
    for(Eigen::Index j=0;j<i;++j)
      if(L(j,j)>0)
        L(i,j)=(G(i,j)-L.row(i).head(j).dot(L.row(j).head(j)))/L(j,j);
    const double d=G(i,i)-L.row(i).head(i).squaredNorm();
    if(d < -tol*std::abs(G(i,i))) stop("Indefinite score Gram matrix");
    if(d > tol*std::abs(G(i,i))) {out(i)=d; L(i,i)=std::sqrt(d);}
  }
  return out;
}

static VectorXd evaluate(Mat W,Mat A,bool cov,int type) {
  validate_data_mat(W,"W",true);
  if(cov) validate_cov_mat(A,"S",1e-8,true);
  else validate_data_mat(A,"X",true);
  validate_mult_dims(A,W);
  const double total=cov ? A.trace() : A.squaredNorm();
  check_total(total);
  if(type<0 || type>2) stop("Unknown PEV type");
  if(!cov) {
    if(type==2) return weights(A,W,total);
    MatrixXd T=scores(A,W);
    return type==0 ? qr(T,total) : raw(T,total);
  }
  if(type==2) {
    VectorXd norm2;
    MatrixXd Q=basis(W,norm2);
    return (Q.cwiseProduct(A*Q)).colwise().sum().transpose()/total;
  }
  MatrixXd SW=A*W;
  if(type==1) return W.cwiseProduct(SW).colwise().sum().transpose()/total;
  return cov_qr(W.transpose()*SW)/total;
}
} // namespace pev

// [[Rcpp::export]]
Eigen::VectorXd pevQRC(const Eigen::Map<Eigen::MatrixXd>& W,
                       const Eigen::Map<Eigen::MatrixXd>& X) {
  return pev::evaluate(W,X,false,0);
}

// [[Rcpp::export]]
Eigen::VectorXd pevCovC(const Eigen::Map<Eigen::MatrixXd>& W,
                        const Eigen::Map<Eigen::MatrixXd>& S) {
  return pev::evaluate(W,S,true,0);
}

// [[Rcpp::export]]
Eigen::VectorXd pevMetricC(const Eigen::Map<Eigen::MatrixXd>& W,
                           const Eigen::Map<Eigen::MatrixXd>& A,
                           bool cov, int type, bool cumulative) {
  VectorXd v=pev::evaluate(W,A,cov,type);
  return cumulative ? pev::cumulative(v) : v;
}

// Center one column at a time, before multiplying, for offset data.
// [[Rcpp::export]]
Eigen::VectorXd pevRawC(const Eigen::Map<Eigen::MatrixXd>& W,
                        const Eigen::Map<Eigen::MatrixXd>& X) {
  spcamethods::sample(X);
  validate_mult_dims(X,W);
  MatrixXd scores = MatrixXd::Zero(X.rows(), W.cols());
  double total = 0;
  for (int k=0; k<X.cols(); ++k) {
    VectorXd x = X.col(k).array() - spcamethods::mean(X,k);
    total += x.squaredNorm();
    for (int j=0; j<W.cols(); ++j)
      if (W(k,j) != 0) scores.col(j).noalias() += W(k,j)*x;
  }
  if (!std::isfinite(total) || total <= 0)
    stop("Raw PEV requires positive finite total data variance");
  return pev::raw(scores,total);
}

