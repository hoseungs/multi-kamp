#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

// Nearby unordered pairs are streamed into annular sums. No N x N matrix or
// list of all pairs is stored. A pair at exactly r is included in that radius.
// [[Rcpp::export]]
Rcpp::List kamp_rect_pair_sums_cpp(Rcpp::NumericVector x,
                                  Rcpp::NumericVector y,
                                  Rcpp::LogicalVector immune,
                                  Rcpp::NumericVector radii,
                                  double width, double height,
                                  double max_edge_weight) {
  const int n = x.size(), p = radii.size();
  const double rmax = radii[p - 1], area = width * height;
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    return x[a] < x[b];
  });
  Rcpp::NumericMatrix rows(n, p);
  std::vector<long double> squared(p, 0.0L), observed(p, 0.0L);
  Rcpp::NumericVector counts(p), R1(p), T(p);
  for (int a = 0; a < n; ++a) {
    if ((a & 255) == 0) Rcpp::checkUserInterrupt();
    const int i = order[a];
    for (int b = a + 1; b < n; ++b) {
      const int j = order[b];
      const double dx = x[j] - x[i];
      if (dx > rmax) break;
      const double dy = std::abs(y[j] - y[i]);
      if (dy > rmax) continue;
      const double d = std::sqrt(dx * dx + dy * dy);
      if (d > rmax) continue;
      const int s = std::lower_bound(radii.begin(), radii.end(), d) - radii.begin();
      const double w = std::min(area / ((width - dx) * (height - dy)),
                                max_edge_weight);
      if (!std::isfinite(w) || w < 0) Rcpp::stop("Invalid translation weight.");
      rows(i, s) += w;
      rows(j, s) += w;
      squared[s] += 2.0L * w * w;
      if (immune[i] && immune[j]) observed[s] += 2.0L * w;
      counts[s] += 2;
    }
  }
  long double running_squared = 0.0L, running_observed = 0.0L;
  for (int s = 0; s < p; ++s) {
    running_squared += squared[s];
    running_observed += observed[s];
    R1[s] = static_cast<double>(running_squared);
    T[s] = static_cast<double>(running_observed);
    if (s > 0) {
      counts[s] += counts[s - 1];
      for (int i = 0; i < n; ++i) rows(i, s) += rows(i, s - 1);
    }
  }
  return Rcpp::List::create(Rcpp::_ ["row_sums"] = rows,
                            Rcpp::_ ["R1_diag"] = R1,
                            Rcpp::_ ["T_observed"] = T,
                            Rcpp::_ ["pair_counts"] = counts);
}
