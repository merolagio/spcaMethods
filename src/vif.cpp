// Variance inflation factors in RcppEigen.
//
//   vifXC(X, ind, tol)  from the data matrix X (n x p), columns centred
//   vifSC(S, ind, tol)  from the covariance or correlation matrix S (p x p)
//
// ind holds 0-based indices of the variables whose VIF is wanted; the default
// (NULL) is all variables. Each VIF is for a regression on ALL the other
// columns of X (or S):
//
//   VIF_i = 1 / (1 - R_i^2) = G_ii * (G^{-1})_ii,   G = X'X or S.
//
// VIF is scale invariant, so X'X and a covariance or correlation matrix give
// the same VIFs. Both functions reduce to the p x p matrix G and never return
// an error for a rank-deficient G; they return a value:
//
// 1. Full rank (the usual case): ONE Cholesky factorisation G = L L' for all
//    variables, instead of one regression per variable:
//      (G^{-1})_ii = || L^{-1} e_i ||^2,
//    one forward substitution per variable, on the trailing block of L only
//    (L^{-1} e_i is zero in its first i entries). G is factorised in place.
//
// 2. Rank deficient (Cholesky fails, or a pivot satisfies
//    L_jj^2 / G_jj < tol): ONE eigendecomposition G = V diag(la) V' and the
//    pseudo-inverse G^+, with eigenvalues la <= tol * max(la) set to zero.
//    R_i^2 is then the squared multiple correlation of x_i with the span of
//    the other variables (the same quantity as with the pseudo-inverse of
//    the leave-one-out matrix), and
//      - if variable i is not involved in any exact linear dependence
//        (its row of the null-space eigenvectors is ~0):  VIF_i = G_ii (G^+)_ii
//      - if it is involved, x_i lies in the span of the others: R_i^2 = 1 and
//        VIF_i = Inf.
//
// Memory: X and S are read through Eigen::Map (no copy). The only p x p
// allocation is G (plus the eigenvectors in the rank-deficient case), and a
// few vectors of length p. Only the lower triangle of G is used.
//
// Missing or non-finite values in X or S give an error (no value exists).
//
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <limits>
#include <vector>

typedef Eigen::Map<Eigen::MatrixXd> MapMat;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Index;

namespace {

// 0-based indices of the variables to report; NULL means all of 0, ..., p - 1.
std::vector<Index> get_ind(const Rcpp::Nullable<Rcpp::IntegerVector>& ind,
                           Index p) {
  std::vector<Index> out;
  if (ind.isNull()) {
    out.resize(p);
    for (Index i = 0; i < p; ++i) out[i] = i;
    return out;
  }
  const Rcpp::IntegerVector v(ind);
  for (int i : v) {
    if (i == NA_INTEGER || i < 0 || i >= p)
      Rcpp::stop("ind must contain 0-based indices between 0 and p - 1");
    out.push_back(i);
  }
  return out;
}

// VIF of variable i (0-based) from the Cholesky factor L (lower triangle) of
// G, and g_ii = G(i, i). z is a work vector of length p.
double vifintC(const MatrixXd& L, double g_ii, Index i, VectorXd& z) {
  const Index m = L.rows() - i;                     // size of trailing block
  z.head(m).setZero();
  z(0) = 1.0;                                       // e_i restricted to block
  L.bottomRightCorner(m, m).triangularView<Eigen::Lower>()
      .solveInPlace(z.head(m));                     // z = L22^{-1} e_1
  return g_ii * z.head(m).squaredNorm();            // G_ii * (G^{-1})_ii
}

// Route 1. G (lower triangle) is overwritten by its Cholesky factor. Returns
// false, with no VIFs, if G is numerically singular.
bool vif_chol(MatrixXd& G, const VectorXd& g, const std::vector<Index>& ind,
              double tol, VectorXd& vif) {
  const Index p = G.rows();
  Eigen::Ref<MatrixXd> Gref(G);
  Eigen::LLT<Eigen::Ref<MatrixXd> > llt(Gref);      // in place, no copy
  if (llt.info() != Eigen::Success) return false;
  // Rounding can leave a tiny positive pivot for an exactly singular G. The
  // squared pivot over G_jj is 1 - R^2 of variable j on the variables before
  // it; below tol, G is numerically singular.
  for (Index j = 0; j < p; ++j)
    if (G(j, j) * G(j, j) < tol * g(j)) return false;
  VectorXd z(p);
  vif.resize(ind.size());
  for (std::size_t j = 0; j < ind.size(); ++j)
    vif(j) = vifintC(G, g(ind[j]), ind[j], z);
  return true;
}

// Route 2. G (lower triangle) is a fresh copy of the Gram matrix.
VectorXd vif_pinv(const MatrixXd& G, const VectorXd& g,
                  const std::vector<Index>& ind, double tol) {
  const Index p = G.rows();
  Eigen::SelfAdjointEigenSolver<MatrixXd> es(G);    // eigenvalues ascending
  const VectorXd& la = es.eigenvalues();
  const MatrixXd& V = es.eigenvectors();
  const double thr = tol * la(p - 1);               // relative to the largest
  // number of zero eigenvalues
  Index q = 0;
  while (q < p && la(q) <= thr) ++q;                // they are the first q
  const double inf = std::numeric_limits<double>::infinity();
  VectorXd vif(ind.size());
  for (std::size_t j = 0; j < ind.size(); ++j) {
    const Index i = ind[j];
    // involvement of variable i in the null space of G
    if (V.row(i).head(q).squaredNorm() > 1e-12) {
      vif(j) = inf;                                 // x_i in span of the others
    } else {
      double ginv = 0.0;                            // (G^+)_ii
      for (Index k = q; k < p; ++k) ginv += V(i, k) * V(i, k) / la(k);
      vif(j) = g(i) * ginv;
    }
  }
  return vif;
}

void check_finite(const VectorXd& g) {
  if (!g.allFinite())                               // NA/NaN/Inf reach G_jj
    Rcpp::stop("matrix contains missing or non-finite values");
}

void gram_X(const MapMat& X, MatrixXd& G) {
  G.setZero();
  G.selfadjointView<Eigen::Lower>().rankUpdate(X.transpose());   // G = X'X
}

} // namespace

// VIFs from the data matrix X (n x p, observations in rows, columns centred).
// ind: 0-based indices of the variables to report, default all.
// tol: relative tolerance for numerical rank deficiency.
// [[Rcpp::export]]
Eigen::VectorXd vifXC(const Eigen::Map<Eigen::MatrixXd> X,
                      Rcpp::Nullable<Rcpp::IntegerVector> ind = R_NilValue,
                      double tol = 1e-10) {
  const Index p = X.cols();
  if (p < 2) Rcpp::stop("vifXC: X must have at least 2 columns");
  const std::vector<Index> idx = get_ind(ind, p);
  MatrixXd G(p, p);
  gram_X(X, G);
  const VectorXd g = G.diagonal();                  // before factorising
  check_finite(g);
  VectorXd vif;
  if (vif_chol(G, g, idx, tol, vif)) return vif;
  gram_X(X, G);                                     // G was overwritten
  return vif_pinv(G, g, idx, tol);
}

// VIFs from the covariance or correlation matrix S (p x p, symmetric).
// ind: 0-based indices of the variables to report, default all.
// tol: relative tolerance for numerical rank deficiency.
// [[Rcpp::export]]
Eigen::VectorXd vifSC(const Eigen::Map<Eigen::MatrixXd> S,
                      Rcpp::Nullable<Rcpp::IntegerVector> ind = R_NilValue,
                      double tol = 1e-10) {
  const Index p = S.cols();
  if (p < 2) Rcpp::stop("vifSC: S must have at least 2 columns");
  if (S.rows() != p) Rcpp::stop("vifSC: S must be a square matrix");
  const std::vector<Index> idx = get_ind(ind, p);
  if (!S.allFinite())                               // off-diagonal NaN too
    Rcpp::stop("matrix contains missing or non-finite values");
  const VectorXd g = S.diagonal();
  // the one copy: S is read-only
  MatrixXd G = S;
  VectorXd vif;
  if (vif_chol(G, g, idx, tol, vif)) return vif;
  G = S;                                            // G was overwritten
  return vif_pinv(G, g, idx, tol);
}

// One-based support. Only selected columns enter the regression.
// [[Rcpp::export]]
Eigen::VectorXd vifSelectedXC(const Eigen::Map<Eigen::MatrixXd>& X,
                              Rcpp::IntegerVector selected, double tol=1e-10) {
  const Index k=selected.size();
  if (k<1 || k>X.cols()) Rcpp::stop("Invalid support size");
  for(int j:selected) if(j<1 || j>X.cols()) Rcpp::stop("Invalid support index");
  if(k==1) return VectorXd::Ones(1);
  MatrixXd G(k,k);
  auto fill=[&]() {
    for(Index j=0;j<k;++j) for(Index i=j;i<k;++i)
      G(i,j)=X.col(selected[i]-1).dot(X.col(selected[j]-1));
  };
  fill();
  VectorXd g=G.diagonal(), vif;
  check_finite(g);
  auto idx=get_ind(R_NilValue,k);
  if(vif_chol(G,g,idx,tol,vif)) return vif;
  fill();
  return vif_pinv(G,g,idx,tol);
}
