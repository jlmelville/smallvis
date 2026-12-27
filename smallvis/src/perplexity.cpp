#include "threads.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include <Rcpp.h>

using namespace Rcpp;

void validate_perplexity(double perplexity, std::size_t available) {
  if (!std::isfinite(perplexity) || perplexity < 1.0 ||
      perplexity > static_cast<double>(available)) {
    stop("Perplexity must be finite and between 1 and the number of "
         "non-self neighbors");
  }
}

// The caller excludes self by passing its index, or size for a kNN row.
template <bool newton>
double shifted_entropy(const double *distances, std::size_t size,
                       std::size_t self, double nearest, double beta,
                       double &variance) {
  double sum_w = 0.0;
  double sum_w_log_w = 0.0;
  double sum_w_log_w2 = 0.0;
  for (std::size_t j = 0; j < size; ++j) {
    if (j != self) {
      const double log_w = -beta * (distances[j] - nearest);
      const double w = std::exp(log_w);
      sum_w += w;
      if (w > 0.0) {
        const double weighted = w * log_w;
        sum_w_log_w += weighted;
        if (newton) {
          sum_w_log_w2 += weighted * log_w;
        }
      }
    }
  }
  const double mean_log_w = sum_w_log_w / sum_w;
  if (newton) {
    variance = sum_w_log_w2 / sum_w - mean_log_w * mean_log_w;
  }
  return std::log(sum_w) - mean_log_w;
}

bool calibrate_row(const double *distances, std::size_t size, std::size_t self,
                   double nearest, double logU, double tol, int max_tries,
                   double &beta, double *row_scale, double *weights,
                   bool newton, double *dint = nullptr) {
  double lower = 0.0;
  double upper = std::numeric_limits<double>::infinity();
  const auto entropy = newton ? shifted_entropy<true> : shifted_entropy<false>;
  double variance = 0.0;
  double diff = entropy(distances, size, self, nearest, beta, variance) - logU;

  for (int tries = 0;
       std::isfinite(diff) && std::abs(diff) > tol && tries < max_tries;
       ++tries) {
    if (diff > 0.0) {
      lower = beta;
    } else {
      upper = beta;
    }
    double next = std::isinf(upper) ? 2 * beta : (lower + upper) / 2;
    // dH/d(log beta) = -Var(log W). Avoid large steps on flat entropy tails.
    if (variance > 0.0) {
      const double step = diff / variance;
      if (std::abs(step) <= std::log(2.0)) {
        const double candidate = beta * std::exp(step);
        if (lower < candidate && candidate < upper) {
          next = candidate;
        }
      }
    }
    beta = next;
    diff = entropy(distances, size, self, nearest, beta, variance) - logU;
  }

  if (!std::isfinite(diff) || std::abs(diff) > tol) {
    return false;
  }
  const double raw_scale = std::exp(-beta * nearest);
  if (row_scale == nullptr && raw_scale == 0.0) {
    return false;
  }
  if (row_scale != nullptr) {
    *row_scale = raw_scale;
  }
  // intd_x2aff() uses the shifted distribution, even when the caller
  // needs raw weights. The latter can underflow for individual neighbors.
  const double offset = row_scale || dint ? nearest : 0.0;
  for (std::size_t j = 0; j < size; ++j) {
    weights[j] = j == self ? 0.0 : std::exp(-beta * (distances[j] - offset));
  }
  if (dint) {
    const double total = std::accumulate(weights, weights + size, 0.0);
    const double H = diff + logU;
    double sum = 0.0;
    for (std::size_t j = 0; j < size; ++j) {
      if (j == self) {
        continue;
      }
      const double p = weights[j] / total;
      sum += (distances[j] - nearest) * p *
             (std::log(p + std::numeric_limits<double>::epsilon()) + H);
      if (!row_scale) {
        weights[j] = std::exp(-beta * distances[j]);
      }
    }
    *dint = -2 * beta * sum;
  }
  return true;
}

std::vector<int>
fallback_rows(const std::vector<unsigned char> &used_fallback) {
  std::vector<int> rows;
  for (std::size_t i = 0; i < used_fallback.size(); ++i) {
    if (used_fallback[i]) {
      rows.push_back(static_cast<int>(i + 1));
    }
  }
  return rows;
}

// Both kNN layouts calibrate in distance order with identical settings.
struct KnnCalibration {
  double perplexity;
  double logU;
  double tol;
  int max_tries;
  bool newton;

  bool calibrate(double *distances, std::size_t k, double &beta,
                 double *row_scale, double *weights) const {
    double sum_d2i = 0.0;
    double nearest = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < k; ++j) {
      distances[j] *= distances[j];
      sum_d2i += distances[j];
      nearest = std::min(nearest, distances[j]);
    }

    const auto width = static_cast<double>(k);
    beta = sum_d2i == 0.0 ? 0.0 : (0.5 * perplexity * width) / sum_d2i;
    if (calibrate_row(distances, k, k, nearest, logU, tol, max_tries, beta,
                      row_scale, weights, newton)) {
      return true;
    }
    std::fill_n(weights, k, 1.0 / width);
    return false;
  }
};

void find_beta(const std::vector<double> &data, std::size_t n, std::size_t d,
               double perplexity, double logU, double tol, int max_tries,
               double *W, std::vector<double> &beta, double *row_scale,
               double *dint, std::vector<unsigned char> &used_fallback,
               std::vector<unsigned char> &raw_underflow, std::size_t start_row,
               std::size_t end_row, bool newton) {

  // Trials use contiguous per-worker storage. Scatter each completed row into
  // R's column-major output once, avoiding quadratic staging and transposes.
  std::vector<double> D2i(n);
  std::vector<double> Wi(n);
  for (std::size_t i = start_row; i < end_row; ++i) {
    const std::size_t i_d = i * d;

    double sum_d2i = 0.0;
    double nearest = std::numeric_limits<double>::infinity();

    // D2
    for (std::size_t j = 0; j < n; ++j) {
      const std::size_t j_d = j * d;
      double dist = 0.0;
      for (std::size_t k = 0; k < d; ++k) {
        double diff = data[i_d + k] - data[j_d + k];
        dist += diff * diff;
      }
      sum_d2i += dist;
      D2i[j] = dist;
      if (i != j) {
        nearest = std::min(nearest, dist);
      }
    }

    // Initial guess for beta: 0.5 * perplexity / mean(D2i)
    beta[i] = sum_d2i == 0.0 ? 0.0 : (0.5 * perplexity * n) / sum_d2i;
    if (!calibrate_row(D2i.data(), n, i, nearest, logU, tol, max_tries, beta[i],
                       row_scale == nullptr ? nullptr : row_scale + i,
                       Wi.data(), newton, dint ? dint + i : nullptr)) {
      used_fallback[i] = 1;
      std::fill(Wi.begin(), Wi.end(), 0.0);
      std::vector<std::size_t> knn_idx;
      knn_idx.reserve(n - 1);
      for (std::size_t j = 0; j < n; ++j) {
        if (j != i) {
          knn_idx.push_back(j);
        }
      }
      const auto n_neighbors =
          std::min(n - 1, static_cast<std::size_t>(std::floor(perplexity)));
      std::partial_sort(knn_idx.begin(), knn_idx.begin() + n_neighbors,
                        knn_idx.end(), [&D2i](std::size_t a, std::size_t b) {
                          return D2i[a] == D2i[b] ? a < b : D2i[a] < D2i[b];
                        });
      for (std::size_t k = 0; k < n_neighbors; ++k) {
        Wi[knn_idx[k]] = 1.0 / n_neighbors;
      }
    }
    // The R search starts from the preceding row's beta. Near a flat
    // entropy target one extra doubling can erase the largest raw weight.
    if (!row_scale) {
      raw_underflow[i] = std::exp(-2 * (beta[i] * nearest)) == 0.0;
    }
    for (std::size_t j = 0; j < n; ++j) {
      W[i + j * n] = Wi[j];
    }
  }
}

// A single marker per target avoids whole-matrix temporary logical vectors.
// Check the unused tail too. Return -1 for the R diagnostic path.
// [[Rcpp::export(rng = false)]]
int saved_width_cpp(const IntegerMatrix &indices,
                    const NumericMatrix &distances) {
  const int n = indices.nrow(), width = indices.ncol();
  if (distances.nrow() != n || distances.ncol() != width) {
    stop("Incompatible neighbor matrices");
  }
  const auto *idx = indices.begin();
  const auto *dist = distances.begin();
  std::vector<int> seen(n, -1);
  int available = width;
  for (int i = 0; i < n; ++i) {
    double previous = 0;
    int count = 0;
    for (int j = 0; j < width; ++j) {
      const auto slot = i + static_cast<std::size_t>(n) * j;
      const int target = idx[slot];
      const double d = dist[slot];
      if (target < 1 || target > n || !std::isfinite(d) || d < 0 ||
          seen[target - 1] == i) {
        return -1;
      }
      seen[target - 1] = i;
      if (target != i + 1) {
        if (d < previous) {
          return -1;
        }
        previous = d;
        ++count;
      }
    }
    available = std::min(available, count);
  }
  return available;
}

// Supplied, validated neighbors for symmetric, normalized sparse t-SNE.
List conditional_columns(const IntegerMatrix &indices,
                         const NumericMatrix &distances, int k,
                         const KnnCalibration &calibration,
                         std::size_t n_threads) {
  const int n = indices.nrow(), width = indices.ncol();
  if (n < 2 || n == std::numeric_limits<int>::max() || k < 1 || k > width ||
      k >= n || n > std::numeric_limits<int>::max() / k) {
    stop("Invalid or oversized neighbor matrices");
  }
  const auto *idx = indices.begin();
  const auto *dist = distances.begin();
  const auto nnz = static_cast<R_xlen_t>(n) * k;
  IntegerVector ids_out(no_init(nnz)), p(no_init(n + 1));
  NumericVector values(no_init(nnz));
  auto *targets = ids_out.begin();
  auto *weights = values.begin();
  for (int i = 0; i <= n; ++i) {
    p[i] = i * k;
  }
  std::vector<unsigned char> fallback(n);
  auto calibrate = [&](std::size_t start, std::size_t end, std::size_t) {
    std::vector<double> d(k), w(k);
    std::vector<std::pair<int, int>> ids(k);
    for (auto i = start; i < end; ++i) {
      int used = 0;
      for (int j = 0; j < width && used < k; ++j) {
        const auto slot = i + static_cast<std::size_t>(n) * j;
        if (idx[slot] < 1 || idx[slot] > n) {
          throw std::invalid_argument("Invalid neighbor");
        }
        const int to = idx[slot] - 1;
        if (to != static_cast<int>(i)) {
          d[used] = dist[slot];
          ids[used] = {to, used};
          ++used;
        }
      }
      if (used != k) {
        throw std::invalid_argument("Too few neighbors");
      }
      double beta, scale;
      fallback[i] = !calibration.calibrate(d.data(), k, beta, &scale, w.data());
      // Calibration follows distance order. Matrix row sums follow target ID.
      std::sort(ids.begin(), ids.end());
      double sum = 0;
      for (const auto &id : ids) {
        sum += w[id.second];
      }
      auto pos = i * k;
      for (const auto &id : ids) {
        targets[pos] = id.first;
        // symmpart halves each input. Undo its scaling in advance
        // so subnormal probabilities are added before halving.
        weights[pos++] = 2.0 * (w[id.second] / sum);
      }
    }
  };
  smallvis::parallel_for(n, n_threads, calibrate);
  checkUserInterrupt();
  const auto rows = fallback_rows(fallback);
  return List::create(_["i"] = ids_out, _["p"] = p, _["x"] = values,
                      _["bad_perp"] = static_cast<int>(rows.size()),
                      _["fallback_rows"] = rows);
}

// [[Rcpp::export]]
List find_beta_knn_cpp(const NumericMatrix &knn_distances,
                       const IntegerMatrix &knn_indices, double perplexity = 15,
                       double tol = 1e-5, int max_tries = 50,
                       bool ret_sparse = false, std::size_t n_threads = 1,
                       bool shift_rows = false, bool newton = false,
                       int compact_k = 0) {
  const std::size_t n = knn_distances.nrow();
  const std::size_t k = knn_distances.ncol();
  const auto available = compact_k > 0 ? static_cast<std::size_t>(compact_k)
                                       : std::min(k, n > 0 ? n - 1 : 0);
  validate_perplexity(perplexity, available);
  if (knn_indices.nrow() != knn_distances.nrow() ||
      knn_indices.ncol() != knn_distances.ncol()) {
    stop("Neighbor index and distance matrices must have the same dimensions");
  }
  const KnnCalibration calibration{perplexity, std::log(perplexity), tol,
                                   max_tries, newton};
  // Compact input can still contain self and extra neighbors.
  if (compact_k != 0) {
    if (!ret_sparse || !shift_rows || compact_k < 1) {
      stop("Compact columns require shifted sparse calibration");
    }
    return conditional_columns(knn_indices, knn_distances, compact_k,
                               calibration, n_threads);
  }

  // Flatten the knn_distances matrix into a vector
  std::vector<double> knn_distances_vec(n * k);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < k; ++j) {
      knn_distances_vec[i * k + j] = knn_distances(i, j);
    }
  }

  std::vector<double> W(n * k, 0.0);
  std::vector<double> beta(n, 0.0);
  std::vector<double> row_scale(shift_rows ? n : 0, 1.0);
  double *scale = shift_rows ? row_scale.data() : nullptr;
  // Each worker owns a disjoint range of row flags.
  std::vector<unsigned char> used_fallback(n, 0);
  auto worker = [&](std::size_t start, std::size_t end, std::size_t) {
    for (auto i = start; i < end; ++i) {
      used_fallback[i] = !calibration.calibrate(
          knn_distances_vec.data() + i * k, k, beta[i],
          scale == nullptr ? nullptr : scale + i, W.data() + i * k);
    }
  };
  smallvis::parallel_for(n, n_threads, worker);
  const auto rows = fallback_rows(used_fallback);
  const auto bad_perp = static_cast<int>(rows.size());

  if (ret_sparse) {
    NumericVector P(n * k);
    std::copy(W.begin(), W.end(), P.begin());
    return List::create(
        Named("P") = P, Named("beta") = beta, Named("bad_perp") = bad_perp,
        Named("fallback_rows") = rows, Named("row_scale") = row_scale);
  } else {
    NumericMatrix P(n, n);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < k; ++j) {
        const auto index = knn_indices(i, j);
        if (index < 1 || static_cast<std::size_t>(index) > n) {
          stop("Neighbor index is out of range");
        }
        P(i, index - 1) = W[i * k + j];
      }
    }
    return List::create(
        Named("P") = P, Named("beta") = beta, Named("bad_perp") = bad_perp,
        Named("fallback_rows") = rows, Named("row_scale") = row_scale);
  }
}

// [[Rcpp::export]]
List find_beta_cpp(const NumericMatrix &X, double perplexity = 15,
                   double tol = 1e-5, int max_tries = 50,
                   std::size_t n_threads = 1, bool shift_rows = false,
                   bool newton = false, bool return_dint = false) {

  std::size_t n = X.nrow();
  std::size_t d = X.ncol();
  validate_perplexity(perplexity, n > 0 ? n - 1 : 0);
  double logU = log(perplexity);

  std::vector<double> X_vec(n * d);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < d; ++j) {
      X_vec[i * d + j] = X(i, j);
    }
  }

  NumericMatrix W(n, n);
  double *W_data = W.begin();
  // Rows that fall back have dimension zero, as in the R implementation.
  std::vector<double> dint(return_dint ? n : 0, 0.0);
  double *dimensions = return_dint ? dint.data() : nullptr;
  std::vector<unsigned char> raw_underflow(shift_rows ? 0 : n, 0);
  std::vector<double> beta(n, 0.0);
  std::vector<double> row_scale(shift_rows ? n : 0, 1.0);
  double *scale = shift_rows ? row_scale.data() : nullptr;
  std::vector<unsigned char> used_fallback(n, 0);
  auto worker = [&](std::size_t start, std::size_t end, std::size_t) {
    find_beta(X_vec, n, d, perplexity, logU, tol, max_tries, W_data, beta,
              scale, dimensions, used_fallback, raw_underflow, start, end,
              newton);
  };
  smallvis::parallel_for(n, n_threads, worker);
  const auto rows = fallback_rows(used_fallback);
  const auto bad_perp = static_cast<int>(rows.size());

  List result = List::create(
      Named("W") = W, Named("beta") = beta, Named("bad_perp") = bad_perp,
      Named("fallback_rows") = rows, Named("row_scale") = row_scale);
  if (!shift_rows) {
    result["raw_underflow"] =
        std::find(raw_underflow.begin(), raw_underflow.end(), 1) !=
        raw_underflow.end();
  }
  if (return_dint) {
    result["dint"] = dint;
  }
  return result;
}
