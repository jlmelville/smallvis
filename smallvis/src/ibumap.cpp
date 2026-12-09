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
                           double b, int workers = 1,
                           bool cauchy_odds = false) {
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
          double coeff;
          if (cauchy_odds) {
            coeff = -2 / (2 + s);
          } else {
            const double w = a * std::pow(s, b);
            coeff = -2 * b * (w / s) / (1 + w);
          }
          dx_out[i] += alpha * std::clamp(coeff * dx, -4.0, 4.0);
          dy_out[i] += alpha * std::clamp(coeff * dy, -4.0, 4.0);
        }
      }
    }
  };
  smallvis::parallel_for(n, workers, work);
  return List::create(_["displacement"] = displacement, _["active"] = active);
}

// R rounds the products before adding them. Keep that order across epochs.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif
// [[Rcpp::export(rng = false)]]
NumericMatrix ibumap_update_cpp(const NumericMatrix &Y,
                                const NumericMatrix &attraction,
                                const NumericMatrix &field,
                                const NumericVector &degree,
                                const NumericVector &damping, double alpha,
                                double negative_sample_rate) {
#ifdef __clang__
#pragma clang fp contract(off)
#endif
  const int n = Y.nrow();
  if (Y.ncol() != 2 || attraction.nrow() != n || attraction.ncol() != 2 ||
      field.nrow() != n || field.ncol() != 2 || degree.size() != n ||
      damping.size() != n)
    stop("Incompatible ibUMAP update dimensions");

  NumericMatrix out = no_init_matrix(n, 2);
  const double *x = Y.begin(), *y = x + n;
  const double *ax = attraction.begin(), *ay = ax + n;
  const double *fx = field.begin(), *fy = fx + n;
  double *next_x = out.begin(), *next_y = next_x + n;
  for (int i = 0; i < n; ++i) {
    const double weight = negative_sample_rate * degree[i] / (2.0 * n);
    const double rx = fx[i] * (alpha * weight), ry = fy[i] * (alpha * weight);
    // Match rowSums on the two squared components before taking the norm.
    const long double squared = static_cast<long double>(rx * rx) + ry * ry;
    const double scale = std::min(
        (4 * alpha) / (std::sqrt(static_cast<double>(squared)) + 1e-12), 1.0);
    next_x[i] = x[i] + (ax[i] * damping[i] + rx * scale);
    next_y[i] = y[i] + (ay[i] * damping[i] + ry * scale);
  }
  SHALLOW_DUPLICATE_ATTRIB(out, Y);
  return out;
}
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
