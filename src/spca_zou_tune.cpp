// Sparse PCA of Zou, Hastie and Tibshirani (2006) with the number of non-zero
// weights of each component chosen by a stopping rule (sPCA_Z and sPCA_C).
//
// Rule, component by component (k = 1, ..., K), the cardinalities of the
// earlier components kept: the smallest cardinality c_k such that
//   PEV(k) >= alpha * PEV of the first k PCs (PCA),
// with PEV either Zou's adjusted variance (sPCA_Z) or PEV_pq of Camacho et al.
// (2025, sPCA_C). Search:
//  (a) candidate from one LARS-EN path with alpha_k fixed: the PEV is evaluated
//      after every step and the path stops at the first c meeting the rule;
//  (b) confirmation with full fits (alternating algorithm to convergence),
//      stepping down (or up) from the candidate by 1, 2, 4, ... and then
//      bisecting, to find the smallest c meeting the rule;
//  (c) every full fit starts from the alpha of the previous one (warm start).
//
// The file also has zSPCA_seq, the sequential sparse PCA of Sjostrand et al.
// (2018, Algorithm 4), with the cardinality either given (as in SpaSM) or
// chosen by the same rule (sPCA_M).
//
// The LARS-EN code (solvebeta and helpers) is in lars_en.h, shared with
// spca_zou.cpp.
// X is passed by reference (Eigen::Map) and is never copied; X'X is never
// formed.

// [[Rcpp::depends(RcppEigen, RSpectra)]]
#include "lars_en.h"
#include <vector>
#include <algorithm>
#include <functional>
#include <limits>
#include <cmath>


namespace {

// ---------------------------------------------------------------- tuning

// Zou's adjusted variance of the weights B (columns normalised): QR of XB
double pev_zou(const MapMat& X, const MatrixXd& B, double totvar) {
  MatrixXd U = X * B;
  Eigen::HouseholderQR<MatrixXd> qr(U);
  const MatrixXd& R = qr.matrixQR();
  double s = 0.0;
  for (int j = 0; j < B.cols(); ++j) s += R(j, j) * R(j, j);
  return s / totvar;
}

// PEV_pq of Camacho et al. (2025) with Q = polar(X'X B), as in spca_zou_cpp
double pev_camacho(const MapMat& X, const MatrixXd& B, double totvar) {
  MatrixXd Q = polar(X.transpose() * (X * B));
  double total;
  VectorXd comp;
  pev_pq(X, B, Q, totvar, total, comp);
  return total;
}

struct ZouFit {
  MatrixXd B, alpha;  // B with normalised columns
  double pev;
  int iterations;
};

// elasticnet::spca (varnum) for K = cards.size() components, started at alpha0
ZouFit zou_fit(const MapMat& X, const std::vector<int>& cards, double lambda,
               const MatrixXd& alpha0, bool camacho, double totvar,
               int max_iter, double eps_conv, int max_steps) {
  const int K = cards.size();
  ZouFit f;
  f.alpha = alpha0;
  f.B.resize(X.cols(), K);
  for (int i = 0; i < K; ++i)
    f.B.col(i) = solvebeta(X, X * f.alpha.col(i), lambda, cards[i], true,
                           max_steps);
  MatrixXd temp = f.B;
  normalize_cols(temp);
  int k = 0;
  double diff = 1.0;
  while (k < max_iter && diff > eps_conv) {
    ++k;
    MatrixXd XB = X * f.B;
    f.alpha = polar(X.transpose() * XB);
    for (int i = 0; i < K; ++i)
      f.B.col(i) = solvebeta(X, X * f.alpha.col(i), lambda, cards[i], true,
                             max_steps);
    MatrixXd B2 = f.B;
    normalize_cols(B2);
    diff = convcheck(B2, temp);
    temp.swap(B2);
  }
  normalize_cols(f.B);
  f.iterations = k;
  f.pev = camacho ? pev_camacho(X, f.B, totvar) : pev_zou(X, f.B, totvar);
  return f;
}

// ---------------------------------------------------------------- zSPCA_seq

// beta for the response X alpha: elastic net by LARS-EN with c non-zero
// weights, or, for lambda = Inf, soft thresholding of X'X alpha keeping its c
// largest entries (as SpaSM spca.m and MEDA spcaZou)
VectorXd seq_beta(const MapMat& X, const VectorXd& alpha, double lambda, int c,
                  int max_steps) {
  const VectorXd Xa = X * alpha;
  if (!std::isinf(lambda)) return solvebeta(X, Xa, lambda, c, true, max_steps);
  VectorXd g = X.transpose() * Xa;
  const int p = g.size();
  if (c >= p) return g;
  std::vector<double> a(p);
  for (int i = 0; i < p; ++i) a[i] = std::abs(g(i));
  std::nth_element(a.begin(), a.begin() + c, a.end(), std::greater<double>());
  const double thr = a[c];                         // (c + 1)-th largest |g|
  return g.array().sign() * (g.array().abs() - thr).max(0.0);
}

struct SeqFit {
  VectorXd beta, alpha;  // beta with unit length (or zero)
  int iterations;
};

// Sjostrand et al. (2018), Algorithm 4, one component: alternate
//   beta_k = EN(X alpha_k), normalised, and
//   alpha_k = (I - A A') X'X beta_k, normalised,
// with A = [alpha_1, ..., alpha_{k-1}] fixed, until beta_k converges
SeqFit seq_component(const MapMat& X, const MatrixXd& A,
                     const VectorXd& alpha0, double lambda, int c,
                     int max_iter, double eps_conv, int max_steps) {
  SeqFit f;
  f.alpha = alpha0;
  f.beta = VectorXd::Zero(X.cols());
  VectorXd beta_old;
  f.iterations = 0;
  while (f.iterations < max_iter) {
    ++f.iterations;
    beta_old = f.beta;
    f.beta = seq_beta(X, f.alpha, lambda, c, max_steps);
    const double nb = f.beta.norm();
    if (nb > 0) f.beta /= nb;
    VectorXd s = X.transpose() * (X * f.beta);
    if (A.cols()) s -= A * (A.transpose() * s);
    const double ns = s.norm();
    if (ns > 0) f.alpha = s / ns;
    // change of beta, up to its sign
    const double d = std::min((f.beta - beta_old).cwiseAbs().maxCoeff(),
                              (f.beta + beta_old).cwiseAbs().maxCoeff());
    if (d < eps_conv) break;
  }
  return f;
}

} // namespace

// [[Rcpp::export(.spca_zou_tune_cpp)]]
Rcpp::List spca_zou_tune_cpp(const Eigen::Map<Eigen::MatrixXd> X, int K,
                             double lambda, bool camacho, double alpha,
                             int max_iter, double eps_conv, int max_steps) {
  const int n = X.rows(), p = X.cols();
  // small-ridge trick: with lambda = 0 and p >= n, LARS-EN (a lasso) can
  // select at most n - 1 variables; a ridge of 1e-6 removes the limit
  const double lam = (lambda == 0.0 && p >= n) ? 1e-6 : lambda;
  const int cmax = (lam > 0) ? p : std::min(p, n - 1);
  const double totvar = X.squaredNorm();
  MatrixXd V = right_sv(X, K);                     // PCA start of elasticnet
  VectorXd pev_pca(K);
  for (int k = 0; k < K; ++k)
    pev_pca(k) = (X * V.leftCols(k + 1)).squaredNorm() / totvar;

  std::vector<int> cards;
  Rcpp::IntegerVector candidate(K), n_fits(K);
  ZouFit best;
  MatrixXd alpha_warm = V.leftCols(1);
  for (int k = 0; k < K; ++k) {
    const double target = alpha * pev_pca(k);
    // warm start: alpha of the last fit, plus the k-th PCA direction
    MatrixXd alpha0(p, k + 1);
    if (k) alpha0.leftCols(k) = best.alpha;
    alpha0.col(k) = V.col(k);

    // (a) candidate from one LARS-EN path with alpha_k fixed
    MatrixXd Bk(p, k + 1);
    if (k) Bk.leftCols(k) = best.B;
    int c0 = cmax;
    StepFn fn = [&](const VectorXd& beta, int na) {
      const double nb = beta.norm();
      if (nb == 0.0) return false;
      Bk.col(k) = beta / nb;
      const double pv = camacho ? pev_camacho(X, Bk, totvar)
                                : pev_zou(X, Bk, totvar);
      if (pv >= target) { c0 = na; return true; }
      return false;
    };
    solvebeta(X, X * alpha0.col(k), lam, cmax, true, max_steps, fn);
    candidate[k] = c0;

    // (b) confirm with full fits: smallest c with PEV >= target
    int fits = 0;
    auto fit_c = [&](int c, ZouFit& out) {
      std::vector<int> cc = cards;
      cc.push_back(c);
      out = zou_fit(X, cc, lam, alpha0, camacho, totvar, max_iter, eps_conv,
                    max_steps);
      alpha0 = out.alpha;                          // (c) warm start
      ++fits;
      return out.pev >= target;
    };
    ZouFit f_hi, f;
    int lo, hi;                                    // lo fails, hi passes
    if (fit_c(c0, f_hi)) {
      hi = c0; lo = 0;                             // c = 0 counts as failing
      for (int step = 1; hi - step > 0; step *= 2) {
        if (fit_c(hi - step, f)) { hi -= step; f_hi = f; }
        else { lo = hi - step; break; }
      }
    } else {
      lo = c0; hi = -1;
      for (int step = 1; hi < 0; step *= 2) {
        const int c = std::min(lo + step, cmax);
        if (fit_c(c, f)) { hi = c; f_hi = f; }
        else if (c == cmax) { hi = cmax; f_hi = f; }  // never met: densest
        else lo = c;
      }
    }
    while (hi - lo > 1) {
      const int mid = lo + (hi - lo) / 2;
      if (fit_c(mid, f)) { hi = mid; f_hi = f; } else lo = mid;
    }
    cards.push_back(hi);
    best = f_hi;
    n_fits[k] = fits;
  }

  // loadings Q and PEV_pq of the final model, as in spca_zou_cpp
  MatrixXd U = X * best.B;
  MatrixXd Q = polar(X.transpose() * U);
  double pq;
  VectorXd pq_comp;
  pev_pq(X, best.B, Q, totvar, pq, pq_comp);
  return Rcpp::List::create(Rcpp::Named("P") = best.B,
                            Rcpp::Named("Q") = Q,
                            Rcpp::Named("cardinality") = cards,
                            Rcpp::Named("pev") = pev_zou(X, best.B, totvar),
                            Rcpp::Named("pev_pq") = pq,
                            Rcpp::Named("pev_pca") = pev_pca,
                            Rcpp::Named("lambda") = lam,
                            Rcpp::Named("candidate") = candidate,
                            Rcpp::Named("n_fits") = n_fits,
                            Rcpp::Named("iterations") = best.iterations);
}

// zSPCA_seq: sequential sparse PCA of Sjostrand et al. (2018, Algorithm 4).
// card: number of non-zero weights per component (SpaSM's -stop); if empty,
// each cardinality is chosen by the sPCA_M rule: the smallest c_k such that
// Zou's adjusted PEV of the first k components >= alpha * PEV of k PCs.
// [[Rcpp::export(.spca_zou_seq_cpp)]]
Rcpp::List spca_zou_seq_cpp(const Eigen::Map<Eigen::MatrixXd> X, int K,
                            const Eigen::Map<Eigen::VectorXi> card,
                            double lambda, double alpha, int max_iter,
                            double eps_conv, int max_steps) {
  const int n = X.rows(), p = X.cols();
  const bool rule = card.size() == 0;
  // small-ridge trick, as in spca_zou_tune_cpp
  const double lam = (lambda == 0.0 && p >= n) ? 1e-6 : lambda;
  const int cmax = (lam > 0) ? p : std::min(p, n - 1);
  const double totvar = X.squaredNorm();
  MatrixXd V = right_sv(X, K);                     // A starts at PCA loadings
  VectorXd pev_pca(K);
  for (int k = 0; k < K; ++k)
    pev_pca(k) = (X * V.leftCols(k + 1)).squaredNorm() / totvar;

  MatrixXd B(p, K), A(p, K);
  Rcpp::IntegerVector cards(K), candidate(K), n_fits(K), iterations(K);
  VectorXd pev(K);
  for (int k = 0; k < K; ++k) {
    const MatrixXd Ak = A.leftCols(k);
    MatrixXd Bk(p, k + 1);
    Bk.leftCols(k) = B.leftCols(k);
    VectorXd alpha0 = V.col(k);
    int fits = 0;
    auto fit_c = [&](int c, SeqFit& out) {
      out = seq_component(X, Ak, alpha0, lam, c, max_iter, eps_conv,
                          max_steps);
      alpha0 = out.alpha;                          // warm start
      ++fits;
      Bk.col(k) = out.beta;
      return pev_zou(X, Bk, totvar);
    };
    SeqFit best;
    if (!rule) {
      cards[k] = std::min(card(k), cmax);
      fit_c(cards[k], best);
    } else {
      const double target = alpha * pev_pca(k);
      // (a) candidate from one LARS-EN path with alpha_k fixed
      int c0 = cmax / 2;
      if (!std::isinf(lam)) {
        c0 = cmax;
        StepFn fn = [&](const VectorXd& beta, int na) {
          const double nb = beta.norm();
          if (nb == 0.0) return false;
          Bk.col(k) = beta / nb;
          if (pev_zou(X, Bk, totvar) >= target) { c0 = na; return true; }
          return false;
        };
        solvebeta(X, X * alpha0, lam, cmax, true, max_steps, fn);
      }
      c0 = std::max(c0, 1);
      candidate[k] = c0;
      // (b) smallest c with PEV >= target: step down or up from the
      // candidate by 1, 2, 4, ..., then bisect (lo fails, hi passes)
      SeqFit f;
      int lo, hi;
      if (fit_c(c0, f) >= target) {
        hi = c0; lo = 0; best = f;
        for (int step = 1; hi - step > 0; step *= 2) {
          if (fit_c(hi - step, f) >= target) { hi -= step; best = f; }
          else { lo = hi - step; break; }
        }
      } else {
        lo = c0; hi = -1;
        for (int step = 1; hi < 0; step *= 2) {
          const int c = std::min(lo + step, cmax);
          if (fit_c(c, f) >= target || c == cmax) { hi = c; best = f; }
          else lo = c;
        }
      }
      while (hi - lo > 1) {
        const int mid = lo + (hi - lo) / 2;
        if (fit_c(mid, f) >= target) { hi = mid; best = f; } else lo = mid;
      }
      cards[k] = hi;
    }
    B.col(k) = best.beta;
    A.col(k) = best.alpha;
    iterations[k] = best.iterations;
    n_fits[k] = fits;
    pev(k) = pev_zou(X, B.leftCols(k + 1), totvar);
  }

  // loadings Q and PEV_pq of the final model, as in spca_zou_tune_cpp
  MatrixXd Q = polar(X.transpose() * (X * B));
  double pq;
  VectorXd pq_comp;
  pev_pq(X, B, Q, totvar, pq, pq_comp);
  return Rcpp::List::create(Rcpp::Named("P") = B,
                            Rcpp::Named("A") = A,
                            Rcpp::Named("Q") = Q,
                            Rcpp::Named("cardinality") = cards,
                            Rcpp::Named("pev") = pev,
                            Rcpp::Named("pev_pq") = pq,
                            Rcpp::Named("pev_pca") = pev_pca,
                            Rcpp::Named("lambda") = lam,
                            Rcpp::Named("candidate") = candidate,
                            Rcpp::Named("n_fits") = n_fits,
                            Rcpp::Named("iterations") = iterations);
}
