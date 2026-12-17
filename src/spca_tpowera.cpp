// Yuan and Zhang (2013), Algorithm 1 and projection deflation (Section 4.2).
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
#include <numeric>
#include <vector>
#include <limits>

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Index;

namespace {
VectorXd truncate_unit(const VectorXd& x, int k) {
  std::vector<Index> order(x.size());
  std::iota(order.begin(), order.end(), 0);
  std::partial_sort(order.begin(), order.begin() + k, order.end(),
    [&x](Index i, Index j) {
      return std::abs(x(i)) == std::abs(x(j)) ? i < j :
        std::abs(x(i)) > std::abs(x(j));
    });
  VectorXd y = VectorXd::Zero(x.size());
  for (int j = 0; j < k; ++j) y(order[j]) = x(order[j]);
  double norm = y.stableNorm();
  if (!std::isfinite(norm) || norm == 0)
    Rcpp::stop("Cannot normalize a zero or non-finite TPower iterate");
  return y / norm;
}
}

// Shared iteration: dense Gram backend or dual/data-matrix backend.
// The wide backend never constructs a p x p matrix and never modifies X.
static Rcpp::List tpower_engine(const Eigen::Map<Eigen::MatrixXd> X,
                          Rcpp::IntegerVector cardinality,
                          const Eigen::Map<Eigen::MatrixXd> init,
                          bool warm_start, int iter_max, double eps, bool fat) {
  const Index p = X.cols(), m = cardinality.size();
  if (X.rows() < 2 || p < 1 || m < 1 || m > std::min(X.rows(), p) ||
      !X.allFinite() || iter_max < 1 || !std::isfinite(eps) || eps <= 0)
    Rcpp::stop("Invalid data or iteration controls");
  if (init.size() && (init.rows() != p || init.cols() != m || !init.allFinite()))
    Rcpp::stop("init must be a finite p x n_comps matrix");
  for (Index j = 0; j < m; ++j)
    if (cardinality[j] < 1 || cardinality[j] > p)
      Rcpp::stop("cardinality must be between 1 and p");

  MatrixXd A, Z;
  const double total = X.squaredNorm();
  if (!std::isfinite(total) || total <= 0)
    Rcpp::stop("X must have positive, finite total sum of squares");
  if (fat) Z = X / std::sqrt(total);
  else {
    A = X.transpose() * X;
    A /= total;
    if (!A.allFinite()) Rcpp::stop("Non-finite Gram matrix");
  }
  MatrixXd W = MatrixXd::Zero(p, m);
  VectorXd objective = VectorXd::Zero(m);
  Rcpp::IntegerVector iterations(m);
  Rcpp::LogicalVector converged(m, false), exhausted(m, false);
  Rcpp::List stage_cardinality(m), stage_iterations(m), stage_converged(m);
  const double zero_tol = 100 * std::numeric_limits<double>::epsilon();

  for (Index j = 0; j < m; ++j) {
    Rcpp::checkUserInterrupt();
    MatrixXd dual;
    if (fat) dual.noalias() = Z * Z.transpose();
    Eigen::SelfAdjointEigenSolver<MatrixXd> es(fat ? dual : A);
    if (es.info() != Eigen::Success) Rcpp::stop("Eigendecomposition failed");
    const Index last = es.eigenvalues().size() - 1;
    const double leading = es.eigenvalues()(last);
    if (leading <= zero_tol) {
      for (Index h = j; h < m; ++h) exhausted[h] = true;
      break;
    }
    VectorXd x;
    if (init.size()) x = init.col(j);
    else if (fat)
      x = Z.transpose() * es.eigenvectors().col(last) / std::sqrt(leading);
    else x = es.eigenvectors().col(last);
    std::vector<int> stages;
    for (int factor = warm_start ? 8 : 1; factor >= 1; factor /= 2) {
      int k = static_cast<int>(std::min<double>(p, double(factor) * cardinality[j]));
      if (stages.empty() || stages.back() != k) stages.push_back(k);
    }
    Rcpp::IntegerVector counts(stages.size());
    Rcpp::LogicalVector flags(stages.size(), false);
    for (size_t s = 0; s < stages.size(); ++s) {
      x = truncate_unit(x, stages[s]);
      for (int it = 0; it < iter_max; ++it) {
        if (it % 100 == 0) Rcpp::checkUserInterrupt();
        VectorXd y;
        if (fat) {
          VectorXd score = Z * x;
          y.noalias() = Z.transpose() * score;
        } else y.noalias() = A * x;
        VectorXd next = truncate_unit(y, stages[s]);
        const double change = std::min((next - x).norm(), (next + x).norm());
        x = next;
        ++counts[s];
        if (change <= eps) { flags[s] = true; break; }
      }
      iterations[j] += counts[s];
    }
    W.col(j) = x;
    VectorXd Ax, score;
    if (fat) {
      score.noalias() = Z * x;
      Ax.noalias() = Z.transpose() * score;
    } else Ax.noalias() = A * x;
    const double q = x.dot(Ax);
    objective(j) = std::max(0.0, q) * total;
    converged[j] = flags[stages.size() - 1];
    stage_cardinality[j] = Rcpp::wrap(stages);
    stage_iterations[j] = counts;
    stage_converged[j] = flags;
    // (I - xx') A (I - xx'), without explicitly forming the projector.
    if (fat) {
      // Z_new = Z (I - xx'); hence its Gram matrix has identical deflation.
      Z.noalias() -= score * x.transpose();
    } else {
      A.noalias() -= x * Ax.transpose();
      A.noalias() -= Ax * x.transpose();
      A.noalias() += q * x * x.transpose();
      A = (0.5 * (A + A.transpose())).eval();
    }
  }
  return Rcpp::List::create(
    Rcpp::Named("V") = W, Rcpp::Named("objective") = objective,
    Rcpp::Named("iterations") = iterations, Rcpp::Named("converged") = converged,
    Rcpp::Named("exhausted") = exhausted,
    Rcpp::Named("stage_cardinality") = stage_cardinality,
    Rcpp::Named("stage_iterations") = stage_iterations,
    Rcpp::Named("stage_converged") = stage_converged);
}

// Existing dense entry point retains its signature.
// [[Rcpp::export(.spca_tpower_cpp)]]
Rcpp::List spca_tpower_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                         Rcpp::IntegerVector cardinality,
                         const Eigen::Map<Eigen::MatrixXd> init,
                         bool warm_start, int iter_max, double eps) {
  return tpower_engine(X, cardinality, init, warm_start, iter_max, eps, false);
}

// [[Rcpp::export(.spca_tpower_fat_cpp)]]
Rcpp::List spca_tpower_fat_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                             Rcpp::IntegerVector cardinality,
                             const Eigen::Map<Eigen::MatrixXd> init,
                             bool warm_start, int iter_max, double eps) {
  return tpower_engine(X, cardinality, init, warm_start, iter_max, eps, true);
}
