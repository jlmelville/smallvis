#include "fft-bernoulli.h"
#include "threads.h"
#include "vendor/zufft.hpp"
#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace {
// Keep only the point data read by the existing spread and gather loops.
struct DirectGrid {
  enum class Status { ready, coincident, too_large };
  std::vector<int> starts;
  std::vector<double> weights;
  std::array<std::vector<double>, 2> xy;
  std::array<int, 2> side{};
  double width = 0;

  static int cell(double position, int boxes) {
    return std::min(static_cast<int>(position), boxes - 1);
  }

  template <typename PaddedLength>
  Status prepare(const NumericMatrix &points, double interval,
                 const NumericVector &fast_boxes, PaddedLength padded_length,
                 double cell_limit, int workers) {
    const int n = points.nrow();
    if (points.ncol() != 2 || n < 1 ||
        n > std::numeric_limits<int>::max() / 9 || !std::isfinite(interval) ||
        interval <= 0)
      Rcpp::stop("Invalid FFT grid input");
    double minimum[2], extent[2];
    for (int axis = 0; axis < 2; ++axis) {
      const double *column = points.begin() + axis * n;
      double low = column[0], high = column[0];
      for (int i = 0; i < n; ++i) {
        if (!std::isfinite(column[i]))
          Rcpp::stop("FFT coordinates must be finite");
        low = std::min(low, column[i]);
        high = std::max(high, column[i]);
      }
      minimum[axis] = low;
      extent[axis] = high - low;
    }
    const double span = std::max(extent[0], extent[1]);
    if (span == 0)
      return Status::coincident;
    const double requested =
        std::max(fast_boxes[0], std::floor(span / interval));
    if (requested > cell_limit)
      return Status::too_large;
    int boxes = static_cast<int>(requested);
    const auto fast =
        std::lower_bound(fast_boxes.begin(), fast_boxes.end(), boxes);
    if (fast != fast_boxes.end())
      boxes = static_cast<int>(*fast);
    width = span / boxes;
    auto position = [&](double distance) { return (distance / span) * boxes; };
    std::array<int, 2> nodes{};
    // Each axis starts at its own minimum in box zero. Its maximum therefore
    // determines the occupied extent without constructing a point-to-cell
    // vector.
    for (int axis = 0; axis < 2; ++axis) {
      nodes[axis] = 3 * (1 + cell(position(extent[axis]), boxes));
    }
    if (4.0 * nodes[0] * nodes[1] > cell_limit)
      return Status::too_large;
    for (int axis = 0; axis < 2; ++axis) {
      side[axis] = padded_length(2 * nodes[axis]);
    }
    if (side[0] <= 0 || side[1] <= 0 ||
        static_cast<double>(side[0]) * side[1] > cell_limit)
      return Status::too_large;
    starts.resize(n);
    weights.resize(9 * n);
    for (auto &column : xy)
      column.resize(n);
    const double *coordinates = points.begin();
    smallvis::parallel_for(n, workers, [&](size_t begin, size_t end, size_t) {
      for (size_t i = begin; i < end; ++i) {
        double basis[2][3];
        int start[2];
        for (int axis = 0; axis < 2; ++axis) {
          const double local = coordinates[axis * n + i] - minimum[axis];
          const double pos = position(local);
          const int box = cell(pos, boxes);
          const double u = 3 * (pos - box) - 1.5;
          basis[axis][0] = u * (u - 1) / 2;
          basis[axis][1] = 1 - u * u;
          basis[axis][2] = u * (u + 1) / 2;
          start[axis] = 3 * box;
          xy[axis][i] = local - extent[axis] / 2;
        }
        starts[i] = start[0] + side[0] * start[1];
        for (int b = 0; b < 3; ++b)
          for (int a = 0; a < 3; ++a)
            weights[9 * i + 3 * b + a] = basis[0][a] * basis[1][b];
      }
    });
    return Status::ready;
  }
};

void fill_kernel(double *out, int nx, int ny, double width, bool squared) {
  const double step = width / 3;
  std::vector<double> dx(nx);
  for (int x = 0; x < nx; ++x) {
    double v = (2 * x >= nx ? x - nx : x) * step;
    dx[x] = v * v;
  }
  for (int y = 0; y < ny; ++y) {
    double v = (2 * y >= ny ? y - ny : y) * step;
    double dy = v * v;
    for (int x = 0; x < nx; ++x) {
      double w = 1 / (1 + (dx[x] + dy));
      out[y * nx + x] = squared ? w * w : w;
    }
  }
}

void spread(double *out, int nx, int ny, const DirectGrid &grid, int field) {
  std::fill_n(out, nx * ny, 0.0);
  for (size_t i = 0; i < grid.starts.size(); ++i) {
    const double q = field == 0 ? 1 : grid.xy[field - 1][i];
    for (int b = 0; b < 3; ++b) {
      const int offset = grid.starts[i] + b * nx;
      for (int a = 0; a < 3; ++a)
        out[offset + a] += grid.weights[9 * i + 3 * b + a] * q;
    }
  }
}

void gather(const double *in, double *out, int nx, int ny,
            const DirectGrid &grid, int workers) {
  smallvis::parallel_for(
      grid.starts.size(), workers, [&](size_t begin, size_t end, size_t) {
        for (size_t i = begin; i < end; ++i) {
          double value = 0;
          for (int b = 0; b < 3; ++b) {
            const int offset = grid.starts[i] + b * nx;
            for (int a = 0; a < 3; ++a)
              value += grid.weights[9 * i + 3 * b + a] * in[offset + a];
          }
          out[i] = value / (nx * ny);
        }
      });
}

struct Spectrum {
  const double *lower;
  const double *upper = nullptr;
  double fraction = 0;

  double operator[](size_t i) const {
    return lower[i] + fraction * (upper[i] - lower[i]);
  }
};

template <typename Kernel>
void multiply_spectrum(double *source, size_t size, const Kernel &kernel) {
  for (size_t i = 0; i < size; i += 2) {
    const double a = source[i], b = source[i + 1];
    const double c = kernel[i], d = kernel[i + 1];
    source[i] = a * c - b * d;
    source[i + 1] = a * d + b * c;
  }
}

// With matching spread and gather weights, the summed potential is <u, K*u>.
// Its spectrum sum is Re(K_hat) * |u_hat|^2 divided by the padded area.
// zufft's unnormalized transforms store only half of the x axis.
template <typename Kernel>
double parseval_mass(const Kernel &kernel, const double *source, int nx,
                     int ny) {
  const int packed_x = nx / 2 + 1;
  long double total = 0;
  for (int y = 0; y < ny; ++y) {
    auto term = [&](int x) {
      const int i = 2 * (y * packed_x + x);
      const double re = source[i], im = source[i + 1];
      return kernel[i] * (re * re + im * im);
    };
    double interior = 0;
    for (int x = 1; x < (nx + 1) / 2; ++x)
      interior += term(x);
    // DC and the even-length Nyquist column each occur once.
    total += term(0) + 2 * interior + (nx % 2 == 0 ? term(nx / 2) : 0);
  }
  return static_cast<double>(total / (nx * ny));
}

struct Workspace {
  Workspace(bool cache_kernels, bool three_field)
      : cache_kernels(cache_kernels), three_field(three_field) {}
  bool cache_kernels;
  bool three_field;
  std::array<int, 2> kernel_side{};
  struct Endpoint {
    double width = -1;
    std::vector<double> data;
  };
  // One pair per kernel. Adjacent levels occupy opposite slots, so crossing
  // a bracket boundary keeps its shared endpoint.
  std::array<std::array<Endpoint, 2>, 2> endpoints;

  std::array<size_t, 2> requests{}, hits{};
  DirectGrid grid;
  std::vector<double> real, source, potential;
  // Keep the largest grid seen during this FFT phase. A new shape always gets
  // fresh layouts, weights and spectra, including when it fits the existing
  // storage.
  static void ensure(std::vector<double> &buffer, size_t size) {
    if (buffer.size() < size)
      std::vector<double>(size).swap(buffer);
  }
};

// A padded real grid and its packed spectrum share the same transform layout
// for all three charges. Transforms are unnormalized and pack the x axis.
struct GridFFT {
  Workspace &ws;
  const zufft_api &api;
  const int workers;
  const size_t shape[2], half[2];
  const size_t spectrum_size;
  const zufft_layout real_layout{2, shape, nullptr},
      packed_layout{2, half, nullptr};
  const int axes[2]{1, 0};

  GridFFT(Workspace &workspace, const zufft_api &api, int workers)
      : ws(workspace), api(api), workers(workers),
        shape{static_cast<size_t>(ws.grid.side[0]),
              static_cast<size_t>(ws.grid.side[1])},
        half{shape[0] / 2 + 1, shape[1]}, spectrum_size(2 * half[0] * half[1]) {
    Workspace::ensure(ws.real, shape[0] * shape[1]);
    Workspace::ensure(ws.source, spectrum_size);
  }

  void check(int status) const {
    if (status != ZUFFT_OK)
      stop("zufft: %s", api.message());
  }

  void forward(double *out) const {
    check(api.r2c(&real_layout, ws.real.data(), &packed_layout, out, 2, axes, 1,
                  1, workers));
  }

  NumericMatrix force(const Spectrum &kernel, bool reuse_mass,
                      int point_workers,
                      long double *sum_mass = nullptr) const {
    const auto &grid = ws.grid;
    const int nx = grid.side[0], ny = grid.side[1];
    const int n = static_cast<int>(grid.starts.size());
    Workspace::ensure(ws.potential, n);
    NumericMatrix result = no_init_matrix(n, 2);
    for (int field = 0; field < 3; ++field) {
      if (field != 0 || !reuse_mass) {
        spread(ws.real.data(), nx, ny, grid, field);
        forward(ws.source.data());
      }
      double *product = ws.source.data();
      if (kernel.upper)
        multiply_spectrum(product, spectrum_size, kernel);
      else
        multiply_spectrum(product, spectrum_size, kernel.lower);
      // Invert y in place, then unpack x into the real grid.
      check(api.c2c(&packed_layout, product, &packed_layout, product, 1, axes,
                    0, 1, workers));
      check(api.c2r(&packed_layout, product, &real_layout, ws.real.data(), 1,
                    axes + 1, 0, 1, workers));
      gather(ws.real.data(), ws.potential.data(), nx, ny, grid, point_workers);
      if (field == 0) {
        if (sum_mass)
          for (int i = 0; i < n; ++i)
            *sum_mass += ws.potential[i];
        for (int axis = 0; axis < 2; ++axis)
          for (int i = 0; i < n; ++i)
            result(i, axis) = grid.xy[axis][i] * ws.potential[i];
      } else {
        for (int i = 0; i < n; ++i)
          result(i, field - 1) -= ws.potential[i];
      }
    }
    return result;
  }
};

double normalization(long double mass, int n) {
  const double Z = static_cast<double>(mass) - n;
  if (!(Z > 0) || !std::isfinite(Z))
    stop("FFT could not estimate a positive normalization. Reduce "
         "grid_interval.");
  return Z;
}
} // namespace

// [[Rcpp::export(rng = false)]]
SEXP zufft_workspace_cpp(bool cache_kernels = false, bool three_field = false) {
  return XPtr<Workspace>(new Workspace(cache_kernels, three_field), true);
}

// [[Rcpp::export(rng = false)]]
NumericVector zufft_kernel_cache_stats_cpp(SEXP workspace) {
  XPtr<Workspace> ws(workspace);
  return NumericVector::create(
      _["mass_requests"] = ws->requests[0], _["mass_hits"] = ws->hits[0],
      _["squared_requests"] = ws->requests[1], _["squared_hits"] = ws->hits[1]);
}

// [[Rcpp::export(rng = false)]]
SEXP zufft_tsne_sums_cpp(SEXP workspace, const NumericMatrix &points,
                         double interval, const NumericVector &fast_boxes,
                         int workers, bool mass_only, bool reuse,
                         bool hybrid = false) {
  XPtr<Workspace> ws(workspace);
  // Resolve the optional provider on the R thread, after requireNamespace().
  const zufft_api *api = zufft_api_get();
  if (!api)
    stop("Incompatible zufft C interface (expected version 1)");
  if (workers < 1 || fast_boxes.size() == 0)
    stop("Invalid FFT settings");
  auto &grid = ws->grid;
  const int n = points.nrow();
  // On smaller layouts, thread startup costs more than the point loops save.
  const int point_workers = n >= 49152 ? workers : 1;
  constexpr double max_cells = 4000000;
  const double limit = hybrid ? std::min(max_cells, 14.0 * n) : max_cells;
  const auto status = grid.prepare(
      points, interval, fast_boxes,
      [&](int n) { return static_cast<int>(api->good_size(n, 1)); }, limit,
      point_workers);
  if (status == DirectGrid::Status::too_large) {
    if (!hybrid)
      stop("FFT padded grid exceeds four million cells. Increase grid_interval "
           "or use Barnes-Hut.");
    // Free the FFT buffers before the caller allocates the mutual tree.
    if (!ws->real.empty()) {
      Workspace empty(ws->cache_kernels, ws->three_field);
      empty.requests = ws->requests;
      empty.hits = ws->hits;
      *ws = std::move(empty);
    }
    return R_NilValue;
  }
  if (status == DirectGrid::Status::coincident) {
    List result = List::create(_["Z"] = static_cast<double>(n) * (n - 1));
    if (!mass_only)
      result["force"] = NumericMatrix(n, 2);
    return result;
  }

  const int nx = grid.side[0], ny = grid.side[1];
  const GridFFT fft(*ws, *api, workers);

  if (ws->cache_kernels && grid.side != ws->kernel_side) {
    ws->kernel_side = grid.side;
    for (auto &pair : ws->endpoints)
      for (auto &entry : pair)
        entry.width = -1;
  }
  auto endpoint = [&](bool squared, size_t slot, double width) {
    // Uncached calls can use a single scratch buffer for both kernels.
    auto &entry = ws->endpoints[ws->cache_kernels && squared][slot];
    ++ws->requests[squared];
    if (ws->cache_kernels && entry.width == width) {
      ++ws->hits[squared];
    } else {
      Workspace::ensure(entry.data, fft.spectrum_size);
      fill_kernel(ws->real.data(), nx, ny, width, squared);
      fft.forward(entry.data.data());
      entry.width = width;
    }
    return entry.data.data();
  };
  auto spectrum = [&](bool squared) -> Spectrum {
    if (!ws->cache_kernels || grid.width == 0)
      return {endpoint(squared, 0, grid.width)};

    constexpr int levels = 64; // Log-spaced cache levels per octave.
    const double position = std::log2(grid.width) * levels;
    const double low = std::floor(position);
    const size_t slot = static_cast<size_t>(static_cast<long long>(low)) % 2;
    const double *lower = endpoint(squared, slot, std::exp2(low / levels));
    if (position == low)
      return {lower};
    const double *upper =
        endpoint(squared, 1 - slot, std::exp2((low + 1) / levels));
    return {lower, upper, position - low};
  };

  double Z = 0;
  if (!ws->three_field) {
    const Spectrum mass_kernel = spectrum(false);
    spread(ws->real.data(), nx, ny, grid, 0);
    fft.forward(ws->source.data());
    const double *source = ws->source.data();
    const double mass = mass_kernel.upper
                            ? parseval_mass(mass_kernel, source, nx, ny)
                            : parseval_mass(mass_kernel.lower, source, nx, ny);
    Z = normalization(mass, n);
    if (mass_only)
      return List::create(_["Z"] = Z);
  }

  // The squared kernel acts on the unit, x and y charges for the force.
  long double sum_a = 0;
  NumericMatrix force =
      fft.force(spectrum(true), reuse && !ws->three_field, point_workers,
                ws->three_field ? &sum_a : nullptr);
  if (ws->three_field) {
    // Pair symmetry gives Z = sum(A) + 2 * sum_i y_i . R_i - n, where
    // A is the squared-kernel unit field and R is the raw repulsive force.
    long double dot = 0;
    for (int axis = 0; axis < 2; ++axis)
      for (int i = 0; i < n; ++i)
        dot += grid.xy[axis][i] * force(i, axis);
    Z = normalization(sum_a + 2 * dot, n);
  }
  List result = List::create(_["Z"] = Z);
  if (!mass_only)
    result["force"] = force;
  return result;
}

// [[Rcpp::export(rng = false)]]
SEXP zufft_umap_field_cpp(SEXP workspace, const NumericMatrix &points,
                          double interval, const NumericVector &fast_boxes,
                          double a, double b, double stabilization,
                          double fine_width, int workers) {
  XPtr<Workspace> ws(workspace);
  const zufft_api *api = zufft_api_get();
  if (!api)
    stop("Incompatible zufft C interface (expected version 1)");
  if (workers < 1 || fast_boxes.size() == 0)
    stop("Invalid FFT settings");
  // Match stats::nextn() in the Bernoulli mesh, including its padded cell
  // limit.
  auto padded_length = [](int length) {
    for (;; ++length) {
      int rest = length;
      for (int factor : {2, 3, 5})
        while (rest % factor == 0)
          rest /= factor;
      if (rest == 1)
        return length;
    }
  };
  auto &grid = ws->grid;
  const int point_workers = points.nrow() >= 49152 ? workers : 1;
  const auto status = grid.prepare(points, interval, fast_boxes, padded_length,
                                   4000000, point_workers);
  if (status == DirectGrid::Status::too_large)
    stop("FFT padded grid exceeds four million cells. Increase grid_interval "
         "or use Barnes-Hut.");
  if (status == DirectGrid::Status::coincident)
    return R_NilValue;

  const GridFFT fft(*ws, *api, workers);
  const double radius = grid.width <= fine_width ? 0 : 1.5 * grid.width;
  smallvis::fill_umap_gradient_grid(ws->real.data(), grid.side[0], grid.side[1],
                                    grid.width / 3, radius, a, b, stabilization,
                                    workers);
  auto &kernel = ws->endpoints[0][0].data;
  Workspace::ensure(kernel, fft.spectrum_size);
  fft.forward(kernel.data());
  return List::create(_["force"] =
                          fft.force({kernel.data()}, false, point_workers),
                      _["radius"] = radius);
}
