#include "threads.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <Rcpp.h>

namespace {
// Mirror smooth_knn_distances() for unit local connectivity and bandwidth.
// Include a reserved self distance of zero in the corrected mean, but not
// in the membership sum. The scale floor matters for tied nearest points.
double calibrate_skd_row(std::vector<double> &row, double rho,
                         long double total, double target) {
  const auto size = row.size() + 1;
  long double mean = total / size;
  long double correction = -mean;
  for (double &distance : row) {
    correction += distance - mean;
    distance = -std::max(0.0, distance - rho);
  }
  mean += correction / size;

  double lo = 0, hi = std::numeric_limits<double>::infinity(), mid = 1;
  for (int iter = 0; iter < 64; ++iter) {
    long double sum = 0;
    for (double offset : row) {
      sum += std::exp(offset / mid);
    }
    const double value = static_cast<double>(sum);
    if (std::abs(value - target) < 1e-5) {
      break;
    }
    if (value > target) {
      hi = mid;
    } else {
      lo = mid;
    }
    mid = std::isinf(hi) ? mid * 2 : (lo + hi) / 2;
  }
  return std::max(mid, 1e-3 * static_cast<double>(mean));
}
} // namespace

// [[Rcpp::export(rng = false)]]
SEXP skd_rows_cpp(const Rcpp::IntegerMatrix &ids,
                  const Rcpp::NumericMatrix &dist, int width, double target,
                  int n_threads) {
  const int n = ids.nrow(), m = ids.ncol();
  if (width < 1 || width >= n || m < width || dist.ncol() != m ||
      dist.nrow() != n || n_threads < 1 || !std::isfinite(target)) {
    Rcpp::stop("Invalid smooth kNN calibration inputs");
  }

  Rcpp::IntegerMatrix index(n, width);
  Rcpp::NumericMatrix weights(n, width);
  Rcpp::NumericVector rho(n), sigma(n);
  const int *id = ids.begin();
  const double *d = dist.begin();
  int *out = index.begin();
  double *w = weights.begin(), *r = rho.begin(), *s = sigma.begin();

  auto block = [&](std::size_t start, std::size_t end, std::size_t) {
    std::vector<double> row(width);
    for (std::size_t i = start; i < end; ++i) {
      int count = 0;
      double first = 0;
      long double total = 0;
      for (int j = 0; j < m && count < width; ++j) {
        const auto p = i + static_cast<std::size_t>(j) * n;
        if (id[p] == static_cast<int>(i + 1)) {
          continue;
        }
        if (id[p] < 1 || id[p] > n || !std::isfinite(d[p]) || d[p] < 0) {
          throw std::invalid_argument("Invalid saved neighbor");
        }
        if (first == 0 && d[p] > 0) {
          first = d[p];
        }
        total += d[p];
        out[i + static_cast<std::size_t>(count) * n] = id[p];
        row[count++] = d[p];
      }
      if (count != width) {
        throw std::invalid_argument("Too few non-self neighbors");
      }
      // All-zero rows need the global mean. R also handles overflow in the
      // row sum. Leave rho at zero to request the original R calculation.
      if (first == 0 || !std::isfinite(total)) {
        continue;
      }
      r[i] = first;
      s[i] = calibrate_skd_row(row, first, total, target);
      for (int j = 0; j < width; ++j) {
        w[i + static_cast<std::size_t>(j) * n] = std::exp(row[j] / s[i]);
      }
    }
  };
  smallvis::parallel_for(n, n_threads, block);
  if (std::find(r, r + n, 0.0) != r + n) {
    return R_NilValue;
  }
  return Rcpp::List::create(Rcpp::_["idx"] = index, Rcpp::_["weight"] = weights,
                            Rcpp::_["rho"] = rho, Rcpp::_["sigma"] = sigma);
}
