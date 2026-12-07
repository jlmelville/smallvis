#include <Rcpp.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

// Each sparse column is one head's adjacency list in the symmetric graph.
// 'due' is private mutable optimizer state, distinct from the fixed periods.
// [[Rcpp::export(rng = false)]]
List ibumap_attraction_cpp(const IntegerVector &p, const IntegerVector &tails,
                           const NumericMatrix &Y, const NumericVector &period,
                           NumericVector due, int epoch, double alpha, double a,
                           double b) {
  const int n = Y.nrow();
  NumericMatrix displacement(n, 2);
  IntegerVector active(n);
  for (int i = 0; i < n; ++i) {
    for (int edge = p[i]; edge < p[i + 1]; ++edge) {
      if (due[edge] > epoch) {
        continue;
      }
      due[edge] += period[edge];
      ++active[i];
      const int j = tails[edge];
      const double dx = Y(i, 0) - Y(j, 0);
      const double dy = Y(i, 1) - Y(j, 1);
      const double s = dx * dx + dy * dy;
      if (s > 0) {
        const double w = a * std::pow(s, b);
        const double coeff = -2 * b * (w / s) / (1 + w);
        displacement(i, 0) += alpha * std::clamp(coeff * dx, -4.0, 4.0);
        displacement(i, 1) += alpha * std::clamp(coeff * dy, -4.0, 4.0);
      }
    }
  }
  return List::create(_["displacement"] = displacement, _["active"] = active);
}
