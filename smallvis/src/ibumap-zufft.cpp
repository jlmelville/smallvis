#include "vendor/zufft.hpp"
#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace {
struct Kernel {
  double width;
  std::vector<double> spectrum;
};

// Interpolate between bin centers, extending the end center to the mesh edge.
int lower_center(double value, double origin, double width, int boxes,
                 double &fraction) {
  const double position = std::clamp((value - origin) / width - 0.5, 0.0,
                                     static_cast<double>(boxes - 1));
  const int lower = std::min(static_cast<int>(position), boxes - 2);
  fraction = position - lower;
  return lower;
}

// One workspace per layout. The curve parameters are fixed for its lifetime.
struct IBUMAPGrid {
  const zufft_api *api;
  const double a, b, gamma;
  const int workers;
  const bool cauchy_odds;
  std::vector<int> bins;
  std::vector<std::array<double, 4>> weights;
  std::vector<double> moments, frequency;
  std::deque<Kernel> kernels;

  IBUMAPGrid(double a, double b, double gamma, int workers, bool cauchy_odds)
      : api(zufft_api_get()), a(a), b(b), gamma(gamma), workers(workers),
        cauchy_odds(cauchy_odds) {
    if (workers < 1)
      stop("Invalid ibUMAP worker count");
    if (!api)
      stop("Incompatible zufft C interface (expected version 1)");
  }

  void check(int status) const {
    if (status != ZUFFT_OK)
      stop("zufft: %s", api->message());
  }

  double repulsion(double s) const {
    if (cauchy_odds)
      return 2 * gamma / ((1 + s) * (2 + s));
    return std::min(4.0,
                    2 * gamma * b / ((0.001 + s) * (1 + a * std::pow(s, b))));
  }

  const std::vector<double> &kernel(int boxes, double width,
                                    const size_t *shape, const size_t *half,
                                    const int *axes) {
    for (const auto &entry : kernels)
      if (entry.width == width)
        return entry.spectrum;

    // Keep spectra for recurring widths on this mesh. On large meshes keep
    // at least the current spectrum. Release the oldest before adding another.
    const size_t size = 2 * half[0] * half[1];
    constexpr size_t cache_bytes = 64 * 1024 * 1024;
    if (kernels.size() >=
        std::max(size_t{1}, cache_bytes / sizeof(double) / size))
      kernels.pop_front();

    const int side = 2 * boxes;
    for (int y = 0; y < side; ++y) {
      const double dy = std::min(y, side - y) * width;
      for (int x = 0; x < side; ++x) {
        const double dx = std::min(x, side - x) * width;
        const double s = dx * dx + dy * dy;
        moments[x + side * y] = x == boxes || y == boxes ? 0.0 : repulsion(s);
      }
    }
    Kernel entry{width, std::vector<double>(size)};
    const zufft_layout real{2, shape, nullptr}, packed{2, half, nullptr};
    check(api->r2c(&real, moments.data(), &packed, entry.spectrum.data(), 2,
                   axes, 1, 1, workers));
    kernels.push_back(std::move(entry));
    return kernels.back().spectrum;
  }
};
} // namespace

// [[Rcpp::export(rng = false)]]
SEXP ibumap_zufft_workspace_cpp(double a, double b, double gamma,
                                int workers = 1, bool cauchy_odds = false) {
  return XPtr<IBUMAPGrid>(new IBUMAPGrid(a, b, gamma, workers, cauchy_odds),
                          true);
}

// [[Rcpp::export(rng = false)]]
NumericMatrix ibumap_zufft_field_cpp(SEXP workspace, const NumericMatrix &Y,
                                     int boxes, double width, double origin,
                                     bool bilinear = false) {
  XPtr<IBUMAPGrid> ws(workspace);
  if (Y.ncol() != 2 || boxes < (bilinear ? 2 : 1) || boxes > 6912 ||
      !std::isfinite(width) || width <= 0 || !std::isfinite(origin))
    stop("Invalid ibUMAP mesh");
  const int n = Y.nrow(), side = 2 * boxes;
  const size_t shape[] = {static_cast<size_t>(side), static_cast<size_t>(side),
                          3};
  const size_t half[] = {shape[0] / 2 + 1, shape[1], 3};
  const size_t cells = shape[0] * shape[1];
  const size_t packed_size = 2 * half[0] * half[1];
  const int axes[] = {1, 0};

  if (ws->moments.size() != 3 * cells) {
    ws->kernels.clear();
    ws->moments.resize(3 * cells);
  }
  ws->frequency.resize(3 * packed_size);
  ws->bins.resize(n);
  const auto &kernel = ws->kernel(boxes, width, shape, half, axes);
  std::fill(ws->moments.begin(), ws->moments.end(), 0.0);
  double *mass = ws->moments.data(), *mx = mass + cells, *my = mx + cells;
  const double *x = Y.begin(), *y = x + n;
  auto bin = [&](double value) {
    return static_cast<int>(std::clamp((value - origin) / width, 0.0,
                                       static_cast<double>(boxes - 1)));
  };
  const std::array<int, 4> offsets{0, 1, side, side + 1};
  if (bilinear) {
    ws->weights.resize(n);
    for (int i = 0; i < n; ++i) {
      double fx, fy;
      const int ix = lower_center(x[i], origin, width, boxes, fx);
      const int iy = lower_center(y[i], origin, width, boxes, fy);
      const int base = ix + side * iy;
      ws->bins[i] = base;
      ws->weights[i] = {(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy,
                        fx * fy};
      for (int k = 0; k < 4; ++k) {
        const int j = base + offsets[k];
        const double w = ws->weights[i][k];
        mass[j] += w;
        mx[j] += w * x[i];
        my[j] += w * y[i];
      }
    }
  } else {
    for (int i = 0; i < n; ++i) {
      const int j = bin(x[i]) + side * bin(y[i]);
      ws->bins[i] = j;
      mass[j] += 1;
      mx[j] += x[i];
      my[j] += y[i];
    }
  }

  // Batch the three 2D transforms, packing the contiguous x axis.
  const zufft_layout real{3, shape, nullptr}, packed{3, half, nullptr};
  double *freq = ws->frequency.data();
  ws->check(
      ws->api->r2c(&real, mass, &packed, freq, 2, axes, 1, 1, ws->workers));
  for (int field = 0; field < 3; ++field) {
    double *source = freq + field * packed_size;
    for (size_t j = 0; j < packed_size; j += 2) {
      const double re = source[j], im = source[j + 1];
      source[j] = re * kernel[j] - im * kernel[j + 1];
      source[j + 1] = re * kernel[j + 1] + im * kernel[j];
    }
  }
  // Invert y in place before unpacking x. The product is no longer needed.
  ws->check(
      ws->api->c2c(&packed, freq, &packed, freq, 1, axes, 0, 1, ws->workers));
  ws->check(ws->api->c2r(&packed, freq, &real, mass, 1, axes + 1, 0,
                         1.0 / cells, ws->workers));
  NumericMatrix force = no_init_matrix(n, 2);
  if (bilinear) {
    for (int i = 0; i < n; ++i) {
      double m = 0, sx = 0, sy = 0;
      for (int k = 0; k < 4; ++k) {
        const int j = ws->bins[i] + offsets[k];
        const double w = ws->weights[i][k];
        m += w * mass[j];
        sx += w * mx[j];
        sy += w * my[j];
      }
      force(i, 0) = x[i] * m - sx;
      force(i, 1) = y[i] * m - sy;
    }
  } else {
    for (int i = 0; i < n; ++i) {
      const int j = ws->bins[i];
      force(i, 0) = x[i] * mass[j] - mx[j];
      force(i, 1) = y[i] * mass[j] - my[j];
    }
  }
  return force;
}
