#include <Rcpp.h>
#include <numeric>
#include <algorithm>
#include <cmath>

// Read the PCA matrix directly from R. Only the output is modified.
// [[Rcpp::export(.spca_naive_cpp)]]
Rcpp::NumericMatrix spca_naive_cpp(const Rcpp::NumericMatrix& V, int k,
                                   const Rcpp::IntegerVector& sizes,
                                   const Rcpp::List& groups) {
  const int p = V.nrow();
  const bool grouped = groups.size() > 0;
  if (k < 1 || k > V.ncol() || (grouped && groups.size() < k) ||
      (sizes.size() != k && !(grouped && sizes.size() == 0)))
    Rcpp::stop("Incompatible number of components");
  Rcpp::NumericMatrix W(p, k);
  std::vector<int> assigned(k, -1);
  if (grouped) {
    struct Pair { double strength; int pc, group; };
    std::vector<Pair> pairs;
    for (int j = 0; j < k; ++j) {
      Rcpp::checkUserInterrupt();
      for (int g = 0; g < groups.size(); ++g) {
        Rcpp::IntegerVector rows = groups[g];
        if (!rows.size()) Rcpp::stop("Empty group");
        long double total = 0;
        for (int i : rows) {
          if (i < 1 || i > p) Rcpp::stop("Invalid group index");
          total += std::abs(V(i - 1, j));
        }
        double mean = total / rows.size();
        if (!std::isfinite(mean)) Rcpp::stop("Invalid PCA weights");
        pairs.push_back({mean, j, g});
      }
    }
    // Strongest available pair first. Ties follow PC then group order.
    std::stable_sort(pairs.begin(), pairs.end(),
      [](const Pair& a, const Pair& b) { return a.strength > b.strength; });
    std::vector<bool> used(groups.size(), false);
    for (const auto& pair : pairs) {
      if (assigned[pair.pc] >= 0 || used[pair.group]) continue;
      assigned[pair.pc] = pair.group;
      used[pair.group] = true;
    }
  }
  std::vector<int> idx;
  if (!grouped) {
    idx.resize(p);
    std::iota(idx.begin(), idx.end(), 0);
  }
  for (int j = 0; j < k; ++j) {
    Rcpp::checkUserInterrupt();
    const double* v = V.begin() + static_cast<size_t>(p) * j;
    if (grouped) {
      Rcpp::IntegerVector rows = groups[assigned[j]];
      idx.clear();
      for (int i : rows) idx.push_back(i - 1);
    }
    // Apply the target only after assigning the complete groups.
    const int available = static_cast<int>(idx.size());
    const int target = sizes.size() ? sizes[j] : available;
    if (target < 1 || target > p) Rcpp::stop("Invalid cardinality");
    const int m = std::min(target, available);
    if (m < available) {
      std::partial_sort(idx.begin(), idx.begin() + m, idx.end(),
        [v](int a, int b) {
          double x = std::abs(v[a]), y = std::abs(v[b]);
          return x == y ? a < b : x > y;
        });
    }
    int nonzero = 0;
    for (int i = 0; i < m; ++i) {
      W(idx[i], j) = v[idx[i]];
      if (v[idx[i]] != 0) ++nonzero;
    }
    if (sizes.size() && nonzero < m)
      Rcpp::warning("PC %d has fewer nonzero weights than requested", j + 1);
    double norm = 0;
    for (int i = 0; i < p; ++i) norm += W(i,j) * W(i,j);
    if (!(norm > 0) || !std::isfinite(norm))
      Rcpp::stop("Invalid or zero retained weights for component %d", j + 1);
    norm = std::sqrt(norm);
    for (int i = 0; i < p; ++i) W(i,j) /= norm;
  }
  return W;
}

