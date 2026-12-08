#include "threads.h"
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
                           double b, int workers = 1) {
  if (workers < 1)
    stop("Invalid ibUMAP worker count");
  const int n = Y.nrow();
  NumericMatrix displacement(n, 2);
  IntegerVector active(n);
  const int *offset = p.begin(), *tail = tails.begin();
  const double *x = Y.begin(), *y = x + n, *periods = period.begin();
  double *next = due.begin(), *dx_out = displacement.begin(),
         *dy_out = dx_out + n;
  int *counts = active.begin();
  // A head owns its output and its outgoing edges' calendar entries.
  auto work = [&](size_t start, size_t end, size_t) {
    for (size_t i = start; i < end; ++i) {
      for (int edge = offset[i]; edge < offset[i + 1]; ++edge) {
        if (next[edge] > epoch) {
          continue;
        }
        next[edge] += periods[edge];
        ++counts[i];
        const int j = tail[edge];
        const double dx = x[i] - x[j];
        const double dy = y[i] - y[j];
        const double s = dx * dx + dy * dy;
        if (s > 0) {
          const double w = a * std::pow(s, b);
          const double coeff = -2 * b * (w / s) / (1 + w);
          dx_out[i] += alpha * std::clamp(coeff * dx, -4.0, 4.0);
          dy_out[i] += alpha * std::clamp(coeff * dy, -4.0, 4.0);
        }
      }
    }
  };
  smallvis::parallel_for(n, workers, work);
  return List::create(_["displacement"] = displacement, _["active"] = active);
}
