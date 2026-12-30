#pragma once
// LARS-EN solver and helpers shared by spca_zou.cpp and spca_zou_tune.cpp.
#include "leading_spectra.h"
#include "shared_linalg.h"
#include <vector>
#include <algorithm>
#include <functional>
#include <limits>
#include <cmath>

using Eigen::MatrixXd;
using Eigen::VectorXd;
typedef Eigen::Map<Eigen::MatrixXd> MapMat;
typedef Eigen::Map<Eigen::VectorXd> MapVec;

// ---------------------------------------------------------------- helpers

// solve R' z = b with R upper triangular (lars::backsolvet)
inline VectorXd backsolvet(const Eigen::Ref<const MatrixXd>& R,
                           const VectorXd& b) {
  return R.transpose().triangularView<Eigen::Lower>().solve(b);
}

// solve R z = b with R upper triangular (backsolve)
inline VectorXd backsolve(const Eigen::Ref<const MatrixXd>& R,
                          const VectorXd& b) {
  return R.triangularView<Eigen::Upper>().solve(b);
}

// remove column k of the Cholesky factor R and restore the triangular form
// with Givens rotations (lars::downdateR / delcol). Row signs may differ from
// the Fortran, which leaves R'R, and hence every quantity used by LARS,
// unchanged.
inline void downdateR(MatrixXd& R, int p, int k) {
  // Shift only the affected columns, then retriangularize their trailing block.
  for (int j=k; j<p-1; ++j) R.col(j).head(j+2)=R.col(j+1).head(j+2);
  for (int j=k; j<p-1; ++j) {
    Eigen::JacobiRotation<double> G;
    G.makeGivens(R(j,j),R(j+1,j));
    R.middleCols(j,p-1-j).applyOnTheLeft(j,j+1,G.adjoint());
    R(j+1,j)=0.0;
  }
}

// elasticnet::convcheck
inline double convcheck(const MatrixXd& b1, const MatrixXd& b2) {
  double out = -std::numeric_limits<double>::infinity();
  for (int j = 0; j < b1.cols(); ++j) {
    double a = (b1.col(j) + b2.col(j)).cwiseAbs().maxCoeff();
    double b = (b1.col(j) - b2.col(j)).cwiseAbs().maxCoeff();
    out = std::max(out, std::min(a, b));
  }
  return out;
}

// first K right singular vectors of X, from the smaller of XX' and X'X
inline MatrixXd right_sv(const MapMat& X, int K) {
  auto eig = spca_partial::gram(X,K);
  if (X.rows() >= X.cols()) return eig.vectors;
  MatrixXd V = X.transpose()*eig.vectors;
  for (int j=0; j<K; ++j) {
    const double norm = V.col(j).norm();
    if (!(norm>0)) Rcpp::stop("Cannot recover a right singular direction");
    V.col(j) /= norm;
  }
  return V;
}

// PEV of the model X ~ X P (Q'P)^+ Q' (Camacho et al. 2025, eq. 21), total
// and per component, without forming the n x m reconstruction (Q'Q = I)
inline void pev_pq(const MapMat& X, const MatrixXd& P, const MatrixXd& Q,
                   double totvar, double& total, VectorXd& comp) {
  MatrixXd QtP = Q.transpose() * P;
  MatrixXd M = QtP.completeOrthogonalDecomposition().pseudoInverse();
  MatrixXd T = (X * P) * M;            // X W with W = P (Q'P)^+
  MatrixXd XQ = X * Q;
  double cross = (T.cwiseProduct(XQ)).sum();
  total = 1.0 - (totvar - 2.0 * cross + T.squaredNorm()) / totvar;
  comp = T.colwise().squaredNorm().transpose() / totvar;
}

// ---------------------------------------------------------------- LARS-EN

// called after each LARS-EN step with the current coefficients and the number
// of active variables; returning true stops the path (used by the tuning rule)
typedef std::function<bool(const VectorXd&, int)> StepFn;

// elasticnet:::solvebeta: elastic-net coefficients of y on x with ridge
// lambda, stopped at the l1 penalty `para` (varnum = false) or at `para`
// non-zero coefficients (varnum = true). The ridge is applied through the
// implicit augmented design [x; sqrt(lambda) I] / sqrt(1 + lambda), never
// formed.
inline VectorXd solvebeta(const MapMat& x, const VectorXd& y, double lambda,
                          double para, bool varnum, int max_steps,
                          const StepFn& stop_fn = nullptr) {
  const int n = x.rows(), m = x.cols();
  const double eps = std::numeric_limits<double>::epsilon();
  int maxvars = (lambda > 0) ? m : ((m == n) ? m : std::min(m, n - 1));
  const double d1 = std::sqrt(lambda), d2 = 1.0 / std::sqrt(1.0 + lambda);
  VectorXd Cvec = (x.transpose() * y) * d2;
  VectorXd r1 = y;                     // residuals, data part
  VectorXd r2 = VectorXd::Zero(m);     // residuals, ridge part
  if (max_steps <= 0) max_steps = 50 * maxvars;
  double current_penalty = Cvec.cwiseAbs().maxCoeff();
  VectorXd beta = VectorXd::Zero(m);
  if (!varnum && current_penalty * 2.0 / d2 <= para) return beta;

  std::vector<int> active, ignores;
  std::vector<double> Sign;
  std::vector<char> state(m, 0);       // 0 inactive, 1 active, 2 ignored
  // Only the leading active.size() square block is live.
  // Reserve the requested support once. Grow on ties or along penalty paths.
  int capacity = !stop_fn && varnum && para>=1 && para<=m ?
    int(std::ceil(para)) : std::min(16,m);
  MatrixXd R(capacity,capacity);
  std::vector<int> inactive, rest, newv;
  inactive.reserve(m); rest.reserve(m);
  VectorXd beta2(m), u1(n);
  bool anydrops = false;
  int k = 0;
  while (k < max_steps && (int)active.size() < maxvars - (int)ignores.size()) {
    ++k;
    inactive.clear();
    for (int i = 0; i < m; ++i) if (state[i] == 0) inactive.push_back(i);
    double Cmax = 0.0;
    for (int i : inactive) Cmax = std::max(Cmax, std::abs(Cvec(i)));
    rest.clear();             // inactive variables that stay inactive
    if (!anydrops) {
      newv.clear();
      for (int i : inactive) {
        if (std::abs(Cvec(i)) == Cmax) newv.push_back(i);
        else rest.push_back(i);
      }
      for (int inew : newv) {
        const double xtx =
          (x.col(inew).squaredNorm() + lambda) / (1.0 + lambda);
        if (active.empty()) {
          R(0,0) = std::sqrt(xtx);
        } else {
          const int na = active.size();
          VectorXd Xtx(na);
          for (int j = 0; j < na; ++j)
            Xtx(j) = x.col(active[j]).dot(x.col(inew)) / (1.0 + lambda);
          VectorXd r = backsolvet(R.topLeftCorner(na,na), Xtx);
          const double rpp = xtx - r.squaredNorm();
          // collinear with the active set: ignore it
          if (rpp <= eps) {
            ignores.push_back(inew);
            state[inew] = 2;
            continue;
          }
          if (na == capacity) {
            capacity = std::min(m, capacity * 2);
            R.conservativeResize(capacity,capacity);
          }
          R.col(na).head(na) = r;
          R(na, na) = std::sqrt(rpp);
        }
        active.push_back(inew);
        state[inew] = 1;
        Sign.push_back((Cvec(inew) > 0) - (Cvec(inew) < 0));
      }
    } else {
      rest = inactive;
    }
    const int na = active.size();
    VectorXd S = Eigen::Map<VectorXd>(Sign.data(), na);
    const auto live = R.topLeftCorner(na,na);
    VectorXd Gi1 = backsolve(live, backsolvet(live, S));
    const double A = 1.0 / std::sqrt(Gi1.dot(S));
    VectorXd w = A * Gi1;
    u1.setZero();
    for (int j = 0; j < na; ++j) u1.noalias() += x.col(active[j]) * w(j);
    u1 *= d2;
    const int nign = ignores.size();
    maxvars = (lambda > 0) ? m - nign : std::min(m - nign, n - 1);
    double gamhat = Cmax / A;
    if (na != maxvars - nign) {        // (sic) as in elasticnet
      for (int i : rest) {
        // ridge part of u is zero off the active set
        const double a = x.col(i).dot(u1) * d2;
        const double C = Cvec(i);
        const double g1 = (Cmax - C) / (A - a), g2 = (Cmax + C) / (A + a);
        if (g1 > eps && g1 < gamhat) gamhat = g1;
        if (g2 > eps && g2 < gamhat) gamhat = g2;
      }
    }
    // variables whose coefficient would cross zero (lasso modification)
    double zmin = gamhat;
    VectorXd z1(na);
    for (int j = 0; j < na; ++j) {
      z1(j) = -beta(active[j]) / w(j);
      if (z1(j) > eps && z1(j) < zmin) zmin = z1(j);
    }
    std::vector<char> drops(na, 0);
    anydrops = false;
    if (zmin < gamhat) {
      gamhat = zmin;
      for (int j = 0; j < na; ++j)
        if (z1(j) == zmin) { drops[j] = 1; anydrops = true; }
    }
    if (!varnum) beta2 = beta;
    for (int j = 0; j < na; ++j) {
      beta(active[j]) += gamhat * w(j);
      r2(active[j]) -= gamhat * d1 * d2 * w(j);
    }
    r1 -= gamhat * u1;
    Cvec.noalias() = x.transpose() * r1;
    Cvec = (Cvec + d1 * r2) * d2;
    const double previous_penalty = current_penalty;
    current_penalty -= std::abs(gamhat * A);
    if (!varnum && current_penalty * 2.0 / d2 <= para) {
      const double s1 = current_penalty * 2.0 / d2;
      const double s2 = previous_penalty * 2.0 / d2;
      beta = (s2 - para) / (s2 - s1) * beta + (para - s1) / (s2 - s1) * beta2;
      beta *= d2;
      break;
    }
    if (anydrops) {
      int live_size = na;
      for (int j = na - 1; j >= 0; --j)
        if (drops[j]) downdateR(R, live_size--, j);
      std::vector<int> a2;
      std::vector<double> s2;
      for (int j = 0; j < na; ++j) {
        if (drops[j]) {
          beta(active[j]) = 0.0;
          state[active[j]] = 0;
        } else {
          a2.push_back(active[j]);
          s2.push_back(Sign[j]);
        }
      }
      active.swap(a2);
      Sign.swap(s2);
    }
    if (varnum && stop_fn && stop_fn(beta, (int)active.size())) break;
    if (varnum && (double)active.size() >= para) break;
  }
  return beta;
}

