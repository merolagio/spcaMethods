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
                              Rcpp::Nullable<Rcpp::NumericMatrix> cross
                                = R_NilValue) {
  const int p = W.rows();
  if (!p || !W.cols()) Rcpp::stop("Empty weights");
  for (const View* A : {&S, &Psi, &Phi, &Total})
    if (A->rows()!=p || A->cols()!=p)
      Rcpp::stop("Incompatible covariance dimensions");

  MatrixXd SW = S*W;
  MatrixXd M = W.transpose()*SW;
  M = (0.5*(M + M.transpose())).eval();
  Eigen::LLT<MatrixXd> chol(M);
  const char* singular = "Component scores are dependent or numerically "
    "singular for S";
  if (chol.info()!=Eigen::Success || M.diagonal().minCoeff()<=0)
    Rcpp::stop("%s",singular);
  VectorXd sd = M.diagonal().array().sqrt();
  M.array().colwise() /= sd.array();
  M.array().rowwise() /= sd.transpose().array();
  Eigen::LLT<MatrixXd> check(M);
  if (check.info()!=Eigen::Success || check.rcond()<1e-12)
    Rcpp::stop("%s",singular);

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

// M contains the generating factors. Its centred column space contains Y.
// Return F such that F F' = Y'Y/(n-1), without forming Y'Y.
// [[Rcpp::export]]
Eigen::MatrixXd sampleFactorC(const Eigen::Map<Eigen::MatrixXd>& Y,
                       const Eigen::Map<Eigen::MatrixXd>& M) {
  if (M.rows()!=Y.rows() || Y.rows()<2 || !M.cols())
    Rcpp::stop("Invalid factors");
  MatrixXd A = M.rowwise()-M.colwise().mean();
  Eigen::HouseholderQR<MatrixXd> qr(A);
  MatrixXd U = qr.householderQ()*
    MatrixXd::Identity(M.rows(),std::min(M.rows(),M.cols()));
  return (Y.transpose()*U)/std::sqrt(double(Y.rows()-1));
}

// F is the sample or model signal factor. For the model phi is diagonal.
// Custom S overrides only the reconstruction metric and its PEV.
// [[Rcpp::export]]
Rcpp::NumericVector compactRecoveryC(const Eigen::Map<Eigen::MatrixXd>& W,
    const Eigen::Map<Eigen::MatrixXd>& X, const Eigen::Map<Eigen::MatrixXd>& Y,
    const Eigen::Map<Eigen::MatrixXd>& N, const Eigen::Map<Eigen::MatrixXd>& F,
    const Eigen::Map<Eigen::VectorXd>& phi, bool model,
    Rcpp::Nullable<Rcpp::NumericMatrix> custom = R_NilValue) {
  const Eigen::Index p=W.rows(), k=W.cols();
  if (!k || !p || X.rows()<2 || X.cols()!=p || Y.cols()!=p || N.cols()!=p ||
      X.rows()!=Y.rows() || X.rows()!=N.rows() || F.rows()!=p || !F.cols() ||
      phi.size()!=p) Rcpp::stop("Incompatible recovery dimensions");
  double df=X.rows()-1, tr;
  MatrixXd SW, T, A=F.transpose()*W;
  if (!model) T.noalias()=X*W;
  if (custom.isNotNull()) {
    Rcpp::NumericMatrix S(custom);
    if (S.ncol()!=p || S.nrow()!=p) Rcpp::stop("Invalid S");
    View V(S.begin(),p,p);
    SW.noalias()=V*W;
    tr=V.trace();
  } else if (model) {
    SW.noalias()=F*A;
    SW.noalias()+=phi.asDiagonal()*W;
    tr=F.squaredNorm()+phi.sum();
  } else {
    SW.noalias()=X.transpose()*T/df;
    tr=X.squaredNorm()/df;
  }
  MatrixXd G=W.transpose()*SW;
  G=(0.5*(G+G.transpose())).eval();
  Eigen::LLT<MatrixXd> chol(G);
  const char* singular="Component scores are dependent or numerically "
    "singular for S";
  if (chol.info()!=Eigen::Success || G.diagonal().minCoeff()<=0)
    Rcpp::stop("%s",singular);
  VectorXd sd=G.diagonal().array().sqrt();
  G.array().colwise()/=sd.array();
  G.array().rowwise()/=sd.transpose().array();
  Eigen::LLT<MatrixXd> check(G);
  if (check.info()!=Eigen::Success || check.rcond()<1e-12)
    Rcpp::stop("%s",singular);
  MatrixXd B=chol.solve(SW.transpose());
  MatrixXd H=B*B.transpose();
  MatrixXd Z=B.transpose()*A.transpose();
  double sig=Z.squaredNorm(), noise, total, cross=0;
  if (model) {
    MatrixXd D=phi.asDiagonal()*W;
    noise=(W.transpose()*D).cwiseProduct(H).sum();
    total=sig+noise;
  } else {
    MatrixXd E=N*W;
    MatrixXd P=Y*W;
    noise=(E.transpose()*E).cwiseProduct(H).sum()/df;
    cross=2*(P.transpose()*E).cwiseProduct(H).sum()/df;
    total=(T.transpose()*T).cwiseProduct(H).sum()/df;
  }
  // ||FF' - ZZ'|| via a common orthonormal basis. Avoid cancellation
  // near exact recovery. Stream columns if the factor is unusually wide.
  double loss=0, denom=0;
  if (2*F.cols()<p) {
    MatrixXd J(p,2*F.cols());
    J << F,Z;
    Eigen::HouseholderQR<MatrixXd> qr(J);
    MatrixXd R=qr.matrixQR().topRows(J.cols()).triangularView<Eigen::Upper>();
    auto L=R.leftCols(F.cols()), U=R.rightCols(F.cols());
    MatrixXd P=L*L.transpose();
    denom=P.squaredNorm();
    loss=(P-U*U.transpose()).squaredNorm();
  } else {
    for (Eigen::Index j=0;j<p;++j) {
      VectorXd v=F*F.row(j).transpose();
      denom+=v.squaredNorm();
      loss+=(v-Z*Z.row(j).transpose()).squaredNorm();
    }
  }
  double pev=custom.isNull()?total/tr:(B.cwiseProduct(SW.transpose())).sum()/tr;
  return Rcpp::NumericVector::create(sig,noise,cross,total,
    std::sqrt(loss/denom),pev);
}
