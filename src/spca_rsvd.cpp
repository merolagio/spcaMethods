// Sparse PCA via regularized SVD (sPCA-rSVD, Shen and Huang 2008, Algorithm 1)
// in RcppEigen. The tuning parameter is the degree of sparsity (number of zero
// loadings), either fixed per component, or chosen
// by the ad hoc CPEV rule of Shen and Huang (Algorithm 3). X is passed by
// reference (Eigen::Map onto R's memory) and is never copied.
//
// Memory: the residual X - U Vt' is never formed; it is applied implicitly
// (U is n x k, Vt is p x k). The start vector of each component is the leading
// singular vector of the residual, taken from its min(n, p) square Gram matrix.
//
// [[Rcpp::depends(RcppEigen, RSpectra)]]
#include "leading_spectra.h"
#include <algorithm>
#include "pev.h"
#include <vector>

typedef Eigen::Map<Eigen::MatrixXd> MapMat;
typedef Eigen::Map<Eigen::VectorXd> MapVec;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Index;

namespace {

// The residual R_k = X - U_k Vt_k', never formed.
struct Residual {
  const MapMat& X;
  MatrixXd U, Vt;  // n x m and p x m; only the first k columns are used
  Index k = 0;
  Residual(const MapMat& X_, Index m, bool orth=false)
    : X(X_), U(X_.rows(), m), Vt(X_.cols(), orth ? 0 : m) {}

  void tmul(const VectorXd& u, VectorXd& out) const {        // out = R_k' u
    out.noalias() = X.transpose() * u;
    if (k) out.noalias() -= Vt.leftCols(k) * (U.leftCols(k).transpose() * u);
  }
  void mul(const VectorXd& v, VectorXd& out) const {         // out = R_k v
    out.noalias() = X * v;
    if (k) out.noalias() -= U.leftCols(k) * (Vt.leftCols(k).transpose() * v);
  }
  // Multiply using only selected columns when the right factor is sparse.
  void selected(const VectorXd& v, VectorXd& out) const {
    if ((v.array()!=0).count() > X.cols()/3) { mul(v,out); return; }
    out.setZero(X.rows());
    for (Index i=0; i<v.size(); ++i)
      if (v(i)!=0) out.noalias() += v(i)*X.col(i);
    if (k) out.noalias() -= U.leftCols(k)*(Vt.leftCols(k).transpose()*v);
  }
  void deflate(const VectorXd& u, const VectorXd& vt) {
    U.col(k) = u; Vt.col(k) = vt; ++k;
  }
};

// soft thresholding h(y) = sign(y) (|y| - l)_+
inline VectorXd soft(const VectorXd& y, double l) {
  return y.array().sign() * (y.array().abs() - l).max(0.0);
}

// MATLAB: AXu = sort(abs(y)); l = AXu(n_zeros), the n_zeros-th smallest |y|
inline double kth_smallest_abs(const VectorXd& y, int n_zeros) {
  std::vector<double> a(y.size());
  for (Index i = 0; i < y.size(); ++i) a[i] = std::abs(y(i));
  std::nth_element(a.begin(), a.begin() + (n_zeros - 1), a.end());
  return a[n_zeros - 1];
}

// Apply the deflated Gram operator without forming a residual matrix.
VectorXd start_vector(const Residual& R, bool wide) {
  const int n=std::min(R.X.rows(),R.X.cols());
  VectorXd x(n), y(n), tmp(std::max(R.X.rows(),R.X.cols()));
  spca_partial::Operator op{n,[&](const double* in,double* out) {
    x=Eigen::Map<const VectorXd>(in,n);
    if(wide) {R.tmul(x,tmp); R.mul(tmp,y);}
    else {R.mul(x,tmp); R.tmul(tmp,y);}
    Eigen::Map<VectorXd>(out,n)=y;
  }};
  auto eig=spca_partial::solve(op,1,[&]() {
    MatrixXd G(n,n);
    VectorXd e=VectorXd::Zero(n);
    for(int j=0;j<n;++j) {
      e(j)=1;
      op.perform_op(e.data(),G.col(j).data());
      e(j)=0;
    }
    return G;
  });
  if (!(eig.values(0)>0)) Rcpp::stop("No residual singular direction");
  if (wide) return eig.vectors.col(0);
  R.mul(eig.vectors.col(0),tmp);
  return tmp.normalized();
}

// Algorithm 1 for one component of the residual R, from the start vector u0,
// with nz zero loadings. Returns u (unit) and v~ (not normalised).
struct Fit {
  VectorXd u, v;
  double l;
  int iter;
  bool converged;
};

Fit fit_component(const Residual& R, const VectorXd& u0, int nz,
                  int iter_max, double eps) {
  Fit f;
  f.u = u0;
  VectorXd Xu(R.X.cols()), Xv(R.X.rows()), u_old;
  R.tmul(f.u, Xu);                                   // R'u = d1 v1

  // alternate (a) v = h_l(R'u) and (b) u = R v / ||R v||
  f.iter = 0;
  double dif = 1.0;
  while (dif > eps && f.iter < iter_max) {
    if (f.iter % 32 == 0) Rcpp::checkUserInterrupt();
    ++f.iter;
    // threshold for nz zero loadings (l = 0 when nz = 0), reset every time
    f.l = nz > 0 ? kth_smallest_abs(Xu, nz) : 0.0;
    f.v = soft(Xu, f.l);                             // (a); Xu = R'u_old
    R.selected(f.v, Xv);
    if (!(Xv.norm()>0)) Rcpp::stop("Zero rSVD update. Check rank and tied weights.");                                  // (b)
    u_old = f.u;
    f.u = Xv / Xv.norm();
    R.tmul(f.u, Xu);                                 // R'u_new, reused in (a)
    dif = (f.u - u_old).norm();
  }
  f.converged = dif <= eps;
  return f;
}

} // namespace

// n_zeros: zero loadings per component (fixed). If grid is not empty, the
// number of zeros of each component is chosen from grid by the ad hoc rule:
// the largest j whose CPEV is at least (1 - drop) times the CPEV at j = 0.
// [[Rcpp::export(.spca_rsvd_cpp)]]
Rcpp::List spca_rsvd_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                         const Eigen::Map<Eigen::VectorXi> n_zeros,
                         const Eigen::Map<Eigen::VectorXi> grid, double drop,
                         int iter_max, double eps) {
  const Index n = X.rows(), p = X.cols(), m = n_zeros.size();
  const Index ng = grid.size();
  const bool wide = n <= p;
  const double totvar = X.squaredNorm();
  if (!X.allFinite() || !(totvar>0)) Rcpp::stop("X must be finite and nonzero");
  Residual R(X, m);
  MatrixXd V(p, m), cpev_grid(ng, m);
  VectorXd lambda(m), d(m), cpev_k(m);
  Rcpp::IntegerVector iterations(m), zeros(m);
  Rcpp::LogicalVector converged(m);

  for (Index c = 0; c < m; ++c) {
    // 1. start: leading singular vector of the residual
    const VectorXd u0 = start_vector(R, wide);
    int nz = n_zeros(c);
    if (ng) {
      // Algorithm 3: CPEV of the first c + 1 PCs for each j in grid
      // (grid[0] = 0 is the peak value)
      MatrixXd Vc(p, c + 1);
      Vc.leftCols(c) = V.leftCols(c);
      for (Index g = 0; g < ng; ++g) {
        Fit f = fit_component(R, u0, grid(g), iter_max, eps);
        Vc.col(c) = f.v / f.v.norm();
        cpev_grid(g, c) = pev::cpev_weights(X, Vc, totvar);
      }
      nz = grid(0);
      for (Index g = 1; g < ng; ++g)
        if (cpev_grid(g, c) >= (1.0 - drop) * cpev_grid(0, c)) nz = grid(g);
    }
    // 2. Algorithm 1 with nz zero loadings
    Fit f = fit_component(R, u0, nz, iter_max, eps);

    // 3. unit-length loading vector; deflate with the rank-one fit u v~'
    d(c) = f.v.norm();
    V.col(c) = f.v / d(c);
    lambda(c) = f.l;
    iterations[c] = f.iter;
    zeros[c] = nz;
    converged[c] = f.converged;

    R.deflate(f.u, f.v);
  }
  cpev_k = pev::cumulative(pev::weights(X,V,totvar));
  return Rcpp::List::create(Rcpp::Named("V") = V,
                            Rcpp::Named("U") = R.U,
                            Rcpp::Named("d") = d,
                            Rcpp::Named("lambda") = lambda,
                            Rcpp::Named("n_zeros") = zeros,
                            Rcpp::Named("cpev") = cpev_k,
                            Rcpp::Named("cpev_grid") = cpev_grid,
                            Rcpp::Named("iterations") = iterations,
                            Rcpp::Named("converged") = converged);
}

// PMA::SPC for complete, column-centred data. The two extractors share
// matrix products but have different starts, stopping and deflation rules.
namespace {
// Ratio of L1 to L2 after shrinkage. No temporary vectors during bisection.
double ratio(const VectorXd& z, double t) {
  double one=0, two=0;
  for (Index i=0; i<z.size(); ++i) {
    double a=std::abs(z(i))-t;
    if (a>0) { one+=a; two+=a*a; }
  }
  return two>0 ? one/std::sqrt(two) : 0;
}

double constrained(const VectorXd& z, double bound, VectorXd& v) {
  double top=z.cwiseAbs().maxCoeff();
  if (!(top>0) || !std::isfinite(top)) Rcpp::stop("Invalid PMA update");
  double lo=0, hi=top;
  if (ratio(z,0)<=bound) hi=0;
  else {
    // When maxima tie, an equal mixture of all maxima may be infeasible.
    // Choose a deterministic optimum with L1=bound and L2=1 on the ties.
    int ties=(z.array().abs()==top).count();
    if (bound<=std::sqrt(double(ties))) {
      v.setZero();
      double a=ties==1 ? 1 : (bound+std::sqrt(std::max(0.,
                         (ties-1.)*(ties-bound*bound))))/ties;
      bool first=true;
      for(Index i=0;i<z.size();++i) if(std::abs(z(i))==top) {
        v(i)=std::copysign(first ? a : (bound-a)/(ties-1.),z(i));
        first=false;
      }
      return top;
    }
    for(int step=0;step<80;++step) {
      double mid=lo+(hi-lo)/2;
      if(mid==lo || mid==hi) break;
      double r=ratio(z,mid);
      if(r>bound) lo=mid;
      else { hi=mid; if(bound-r<1e-11) break; }
    }
  }
  v.array()=z.array().sign()*(z.array().abs()-hi).max(0.);
  double norm=v.norm();
  if (!(norm>0)) Rcpp::stop("Degenerate threshold. Check input scaling.");
  v/=norm;
  return hi;
}
}

// [[Rcpp::export(.spca_pma_cpp)]]
Rcpp::List spca_pma_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                        double bound, int m, bool orth, int iter_max,
                        double eps, Rcpp::Nullable<Rcpp::NumericMatrix> init) {
  const int n=X.rows(), p=X.cols();
  if(m<1 || m>std::min(n,p) || !(bound>=1 && bound<=std::sqrt(double(p))) ||
     iter_max<1 || !(eps>0) || !X.allFinite()) Rcpp::stop("Invalid PMA input");
  const double scale=X.norm();
  if(!(scale>0) || !std::isfinite(scale)) Rcpp::stop("Invalid data norm");
  MatrixXd V(p,m);
  if(init.isNotNull()) {
    Rcpp::NumericMatrix a(init.get());
    if(a.nrow()!=p || a.ncol()!=m) Rcpp::stop("Invalid initial dimensions");
    V=Eigen::Map<const MatrixXd>(a.begin(),p,m);
  } else {
    // PMA starts from the original X for every component.
    auto ev=spca_partial::gram(X,m);
    if(n<p) V.noalias()=X.transpose()*ev.vectors;
    else V=ev.vectors;
  }
  Residual R(X,m,orth);
  VectorXd z(p),v(p),u(n),last(n),d(m),lambda(m);
  Rcpp::IntegerVector iterations(m);
  Rcpp::LogicalVector converged(m,false);
  for(int j=0;j<m;++j) {
    v=V.col(j);
    double nv=v.norm();
    if(!(nv>0) || !std::isfinite(nv)) Rcpp::stop("Invalid start for component %d",j+1);
    v/=nv; V.col(j)=v;
    for(int it=0;it<iter_max;++it) {
      Rcpp::checkUserInterrupt();
      R.selected(v,u);
      if(orth && j) {
        // Reorthogonalise against earlier fitted left factors.
        for(int pass=0;pass<2;++pass)
          for(int h=0;h<j;++h) u.noalias()-=R.U.col(h).dot(u)*R.U.col(h);
      }
      double nu=u.norm();
      if(!(nu>scale*std::numeric_limits<double>::epsilon()*10))
        Rcpp::stop("No usable direction at component %d. Check rank or starts.",j+1);
      u/=nu;
      R.tmul(u,z);
      lambda(j)=constrained(z,bound,v);
      iterations[j]=it+1;
      bool done=(V.col(j)-v).lpNorm<1>()<=eps;
      if(orth && j) done=done && it>0 && (last-u).lpNorm<1>()<=eps;
      V.col(j)=v;
      if(done) {converged[j]=true; break;}
      last=u;
    }
    d(j)=z.dot(v);
    if(orth) R.U.col(j)=u;
    else R.deflate(u,d(j)*v);
  }
  // Sign convention: the first nonzero weight of each component is positive.
  // u flips with v, so d and the fitted term d u v' are unchanged.
  for(int j=0;j<m;++j)
    for(int i=0;i<p;++i)
      if(V(i,j)!=0) {
        if(V(i,j)<0) { V.col(j)*=-1; R.U.col(j)*=-1; }
        break;
      }
  return Rcpp::List::create(Rcpp::Named("V")=V,Rcpp::Named("U")=R.U,
    Rcpp::Named("cpev")=pev::cumulative(pev::weights(X,V,scale*scale)),
    Rcpp::Named("d")=d,Rcpp::Named("lambda")=lambda,
    Rcpp::Named("iterations")=iterations,Rcpp::Named("converged")=converged);
}
