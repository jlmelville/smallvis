#include "threads.h"
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

using Rcpp::_;
using Rcpp::List;
using Rcpp::NumericMatrix;

namespace {
struct Point {
  double x, y;
  int row;
};

// Local affine vector field around the cell's centroid.
struct Field {
  double x = 0, y = 0, xx = 0, xy = 0, yy = 0;

  void inherit(const Field &p, double dx, double dy) {
    x += p.x + p.xx * dx + p.xy * dy;
    y += p.y + p.xy * dx + p.yy * dy;
    xx += p.xx;
    xy += p.xy;
    yy += p.yy;
  }
};

struct Cell {
  int lo, hi, left = -1, right = -1;
  double x = 0, y = 0, radius = 0, xx = 0, xy = 0, yy = 0;

  int size() const { return hi - lo; }
};

struct Force {
  double x = 0, y = 0;
};

struct Sums {
  Sums(size_t n, size_t cells) : forces(n), fields(cells) {}
  std::vector<Force> forces;
  std::vector<Field> fields;
  double mass = 0;
  void merge(const Sums &other) {
    mass += other.mass;
    for (size_t i = 0; i < forces.size(); ++i) {
      forces[i].x += other.forces[i].x;
      forces[i].y += other.forces[i].y;
    }
    for (size_t i = 0; i < fields.size(); ++i) {
      Field &f = fields[i];
      const Field &g = other.fields[i];
      f.x += g.x;
      f.y += g.y;
      f.xx += g.xx;
      f.xy += g.xy;
      f.yy += g.yy;
    }
  }
};

using Pair = std::pair<int, int>;

struct CauchyInteraction {
  double scale(double x, double y) const { return 1 + x * x + y * y; }

  template <bool Gradient>
  Force point_pair(double x, double y, double &mass) const {
    const double w = 1 / scale(x, y);
    mass += w;
    if constexpr (Gradient)
      return {x * w * w, y * w * w};
    return {};
  }

  // Second-order cell-average force and mass, first-order variation within
  // each target. Source and target offsets have zero mean by construction.
  template <bool Gradient>
  void summarize(const std::vector<Cell> &cells, int ia, int ib, double x,
                 double y, double scale, Sums &s) const {
    const Cell &a = cells[ia], &b = cells[ib];
    const double w = 1 / scale;
    double xx = a.xx + b.xx, xy = a.xy + b.xy, yy = a.yy + b.yy;
    double cx = xx * x + xy * y, cy = xy * x + yy * y, trace = xx + yy;
    double radial = x * cx + y * cy, w2 = w * w, w3 = w2 * w;
    s.mass += static_cast<double>(a.size()) * b.size() *
              (w - w2 * trace + 4 * w3 * radial);
    if (!Gradient)
      return;
    double factor = w2 - 2 * w3 * trace + 12 * w3 * w * radial;
    double fx = factor * x - 4 * w3 * cx, fy = factor * y - 4 * w3 * cy;
    auto add = [&](Field &f, double mass, double sign) {
      f.x += sign * mass * fx;
      f.y += sign * mass * fy;
      f.xx += mass * (w2 - 4 * w3 * x * x);
      f.xy -= mass * 4 * w3 * x * y;
      f.yy += mass * (w2 - 4 * w3 * y * y);
    };
    add(s.fields[ia], b.size(), 1);
    add(s.fields[ib], a.size(), -1);
  }
};

// For UMAP, the raw force from a pair at displacement r is r * f(|r|^2).
// Head weights belong to the individual points and are applied after traversal.
struct UmapInteraction {
  double a, b, stabilization, eps;
  double scale(double x, double y) const { return x * x + y * y; }

  double score(double q) const { return std::log1p(eps) - std::log1p(eps - q); }

  template <bool Gradient>
  Force point_pair(double x, double y, double &mass) const {
    const double s = scale(x, y), u = a * std::pow(s, b);
    if constexpr (Gradient) {
      const double f = b / ((s + stabilization) * (1 + u));
      return {x * f, y * f};
    } else {
      mass += score(1 / (1 + u));
      return {};
    }
  }

  template <bool Gradient>
  void summarize(const std::vector<Cell> &cells, int ia, int ib, double x,
                 double y, double s, Sums &sums) const {
    const Cell &left = cells[ia], &right = cells[ib];
    const double xx = left.xx + right.xx, xy = left.xy + right.xy,
                 yy = left.yy + right.yy;
    const double cx = xx * x + xy * y, cy = xy * x + yy * y;
    const double trace = xx + yy, radial = x * cx + y * cy;
    const double u = a * std::pow(s, b);
    if constexpr (Gradient) {
      // f, f' and f'' with respect to squared distance. The covariance
      // accounts for the spread of both cells around their centroids.
      const double r = u / (1 + u), inv = 1 / (s + stabilization);
      const double f = b * inv / (1 + u);
      const double log1 = -inv - b * r / s;
      const double log2 = inv * inv + b * r * (1 - b * (1 - r)) / (s * s);
      const double df = f * log1, ddf = f * (log1 * log1 + log2);
      const double factor = f + df * trace + 2 * ddf * radial;
      const double fx = factor * x + 2 * df * cx, fy = factor * y + 2 * df * cy;
      auto add = [&](Field &v, double count, double sign) {
        v.x += sign * count * fx;
        v.y += sign * count * fy;
        v.xx += count * (f + 2 * df * x * x);
        v.xy += count * 2 * df * x * y;
        v.yy += count * (f + 2 * df * y * y);
      };
      add(sums.fields[ia], right.size(), 1);
      add(sums.fields[ib], left.size(), -1);
    } else {
      // The complement loss is log(1 + 1/d), d = eps + (1 + eps) * u.
      const double d = eps + (1 + eps) * u;
      const double slope = ((1 + eps) * u / d) * (b / s);
      const double first = -slope / (1 + d);
      const double second = first * ((b - 1) / s - slope * (1 + d / (1 + d)));
      sums.mass += static_cast<double>(left.size()) * right.size() *
                   (score(1 / (1 + u)) + first * trace + 2 * second * radial);
    }
  }
};

template <typename Interaction> class MutualTree {
public:
  explicit MutualTree(const NumericMatrix &Y, Interaction kernel = {})
      : kernel(kernel) {
    points.reserve(Y.nrow());
    for (int i = 0; i < Y.nrow(); ++i) {
      const double x = Y(i, 0), y = Y(i, 1);
      if (!std::isfinite(x) || !std::isfinite(y))
        Rcpp::stop("Mutual tree coordinates must be finite");
      points.push_back({x, y, i});
    }
    build(0, points.size());
  }

  void refit(const NumericMatrix &Y) {
    if (static_cast<size_t>(Y.nrow()) != points.size())
      Rcpp::stop("Mutual tree refit requires the same number of points");
    for (Point &p : points) {
      p.x = Y(p.row, 0);
      p.y = Y(p.row, 1);
      if (!std::isfinite(p.x) || !std::isfinite(p.y))
        Rcpp::stop("Mutual tree coordinates must be finite");
    }
    for (Cell &cell : cells)
      update_geometry(cell);
  }

  template <bool Gradient> List evaluate(double theta, int threads) {
    theta2 = theta * theta;
    const size_t n = Gradient ? points.size() : 0;
    const size_t nc = Gradient ? cells.size() : 0;
    Sums total(n, nc);
    const size_t capacity =
        std::min<size_t>((points.size() + 255) / 256,
                         std::max(1u, std::thread::hardware_concurrency()));
    const size_t workers = smallvis::worker_count(capacity, threads);
    if (workers == 1) {
      visit<Gradient>(0, 0, total);
    } else {
      // Stop the ordinary walk at a shallow frontier. Accepted ancestors
      // and direct leaf pairs above it have already contributed exactly once.
      std::vector<Pair> tasks;
      int depth = 0;
      for (size_t width = 1; width < 32 * workers; width *= 2)
        ++depth;
      visit<Gradient>(0, 0, total, &tasks, depth);
      const size_t count = std::min(workers, tasks.size());
      std::vector<Sums> partial;
      for (size_t i = 0; i < count; ++i)
        partial.emplace_back(n, nc);
      smallvis::parallel_for(
          count, count, [&](size_t start, size_t end, size_t) {
            for (size_t w = start; w < end; ++w)
              for (size_t t = w; t < tasks.size(); t += count)
                visit<Gradient>(tasks[t].first, tasks[t].second, partial[w]);
          });
      for (const auto &part : partial)
        total.merge(part);
    }
    if (!Gradient)
      return List::create(_["Z"] = 2 * total.mass);
    NumericMatrix force(points.size(), 2);
    distribute(0, total, force);
    return List::create(_["Z"] = 2 * total.mass, _["force"] = force);
  }

private:
  Interaction kernel;
  std::vector<Point> points;
  std::vector<Cell> cells;
  double theta2 = 0;

  void update_geometry(Cell &cell) const {
    cell.x = cell.y = cell.xx = cell.xy = cell.yy = cell.radius = 0;
    for (int i = cell.lo; i < cell.hi; ++i) {
      cell.x += points[i].x;
      cell.y += points[i].y;
    }
    cell.x /= cell.size();
    cell.y /= cell.size();
    for (int i = cell.lo; i < cell.hi; ++i) {
      double x = points[i].x - cell.x, y = points[i].y - cell.y;
      cell.radius = std::max(cell.radius, x * x + y * y);
      cell.xx += x * x;
      cell.xy += x * y;
      cell.yy += y * y;
    }
    cell.radius = std::sqrt(cell.radius);
    cell.xx /= cell.size();
    cell.xy /= cell.size();
    cell.yy /= cell.size();
  }

  int build(int lo, int hi) {
    const int id = cells.size();
    Cell cell{lo, hi};
    update_geometry(cell);
    cells.push_back(cell);
    if (cell.size() > 12) {
      int mid = lo + (hi - lo) / 2;
      bool along_x = cell.xx >= cell.yy;
      std::nth_element(points.begin() + lo, points.begin() + mid,
                       points.begin() + hi,
                       [along_x](const Point &a, const Point &b) {
                         return along_x ? a.x < b.x : a.y < b.y;
                       });
      int left = build(lo, mid), right = build(mid, hi);
      cells[id].left = left;
      cells[id].right = right;
    }
    return id;
  }

  template <bool Gradient>
  void visit(int ia, int ib, Sums &s, std::vector<Pair> *frontier = nullptr,
             int depth = 0) const {
    if (frontier && depth == 0) {
      frontier->emplace_back(ia, ib);
      return;
    }
    const Cell &a = cells[ia], &b = cells[ib];
    bool same = ia == ib;
    if (!same) {
      double x = a.x - b.x, y = a.y - b.y, scale = kernel.scale(x, y);
      double radius = a.radius + b.radius;
      double radius2 = radius * radius;
      if (radius2 < theta2 * scale) {
        kernel.template summarize<Gradient>(cells, ia, ib, x, y, scale, s);
        return;
      }
    }
    if (a.left < 0 && b.left < 0) {
      double mass = 0;
      for (int i = a.lo; i < a.hi; ++i) {
        const Point &p = points[i];
        for (int j = same ? i + 1 : b.lo; j < b.hi; ++j) {
          const Point &q = points[j];
          const Force f =
              kernel.template point_pair<Gradient>(p.x - q.x, p.y - q.y, mass);
          if constexpr (Gradient) {
            s.forces[i].x += f.x;
            s.forces[i].y += f.y;
            s.forces[j].x -= f.x;
            s.forces[j].y -= f.y;
          }
        }
      }
      s.mass += mass;
    } else if (same) {
      visit<Gradient>(a.left, a.left, s, frontier, depth - 1);
      visit<Gradient>(a.left, a.right, s, frontier, depth - 1);
      visit<Gradient>(a.right, a.right, s, frontier, depth - 1);
    } else if (b.left < 0 || (a.left >= 0 && a.radius >= b.radius)) {
      visit<Gradient>(a.left, ib, s, frontier, depth - 1);
      visit<Gradient>(a.right, ib, s, frontier, depth - 1);
    } else {
      visit<Gradient>(ia, b.left, s, frontier, depth - 1);
      visit<Gradient>(ia, b.right, s, frontier, depth - 1);
    }
  }

  void distribute(int idx, Sums &s, NumericMatrix &force) const {
    const Cell &a = cells[idx];
    if (a.left >= 0) {
      for (int id : {a.left, a.right}) {
        const Cell &child = cells[id];
        s.fields[id].inherit(s.fields[idx], child.x - a.x, child.y - a.y);
        distribute(id, s, force);
      }
    } else {
      for (int i = a.lo; i < a.hi; ++i) {
        const Point &p = points[i];
        double x = p.x - a.x, y = p.y - a.y;
        force(p.row, 0) = s.forces[i].x + s.fields[idx].x +
                          s.fields[idx].xx * x + s.fields[idx].xy * y;
        force(p.row, 1) = s.forces[i].y + s.fields[idx].y +
                          s.fields[idx].xy * x + s.fields[idx].yy * y;
      }
    }
  }
};

template <typename Interaction> struct MutualWorkspace {
  MutualWorkspace(int interval, int refit_after)
      : interval(interval), cycle_step(-refit_after) {}
  const int interval;
  // Negative steps rebuild during warmup. Step zero builds the first tree
  // in each periodic cycle, and positive steps refit it.
  int cycle_step;
  std::unique_ptr<MutualTree<Interaction>> tree;

  List gradient(const NumericMatrix &Y, double theta, int threads,
                Interaction kernel = {}) {
    if (cycle_step <= 0) {
      tree.reset();
      tree = std::make_unique<MutualTree<Interaction>>(Y, kernel);
    } else {
      tree->refit(Y);
    }
    List result = tree->template evaluate<true>(theta, threads);
    if (++cycle_step == interval)
      cycle_step = 0;
    return result;
  }
};
using CauchyWorkspace = MutualWorkspace<CauchyInteraction>;
using UmapWorkspace = MutualWorkspace<UmapInteraction>;
} // namespace

// [[Rcpp::export(rng = false)]]
SEXP mutual_workspace_cpp(int rebuild_interval, bool umap = false,
                          int refit_after = 0) {
  if (rebuild_interval < 1)
    Rcpp::stop("rebuild_interval must be a positive integer");
  if (refit_after < 0)
    Rcpp::stop("refit_after must be a nonnegative integer");
  if (umap)
    return Rcpp::XPtr<UmapWorkspace>(
        new UmapWorkspace(rebuild_interval, refit_after), true,
        Rf_install("smallvis_mutual_umap"));
  return Rcpp::XPtr<CauchyWorkspace>(
      new CauchyWorkspace(rebuild_interval, refit_after), true,
      Rf_install("smallvis_mutual"));
}

// [[Rcpp::export(rng = false)]]
List mutual_cauchy_cpp(const NumericMatrix &Y, double theta, bool mass_only,
                       int n_threads = 0, SEXP workspace = R_NilValue) {
  if (n_threads < 0)
    Rcpp::stop("n_threads must be nonnegative");
  if (Y.ncol() != 2 || Y.nrow() < 2)
    Rcpp::stop("Mutual tree requires at least two points in two dimensions");
  if (!std::isfinite(theta) || theta < 0)
    Rcpp::stop("Mutual tree theta must be finite and nonnegative");
  if (!mass_only && workspace != R_NilValue) {
    if (TYPEOF(workspace) != EXTPTRSXP ||
        R_ExternalPtrTag(workspace) != Rf_install("smallvis_mutual"))
      Rcpp::stop("Invalid mutual tree workspace");
    Rcpp::XPtr<CauchyWorkspace> state(workspace);
    return state->gradient(Y, theta, n_threads);
  }
  MutualTree<CauchyInteraction> tree(Y);
  return mass_only ? tree.evaluate<false>(theta, n_threads)
                   : tree.evaluate<true>(theta, n_threads);
}

// [[Rcpp::export(rng = false)]]
SEXP mutual_umap_field_cpp(const NumericMatrix &Y, double theta, int n_threads,
                           double a, double b, double stabilization, double eps,
                           bool gradient, SEXP workspace = R_NilValue) {
  if (Y.ncol() != 2 || Y.nrow() < 2)
    Rcpp::stop("Mutual tree requires at least two points in two dimensions");
  const UmapInteraction kernel{a, b, stabilization, eps};
  if (gradient && workspace != R_NilValue) {
    if (TYPEOF(workspace) != EXTPTRSXP ||
        R_ExternalPtrTag(workspace) != Rf_install("smallvis_mutual_umap"))
      Rcpp::stop("Invalid UMAP mutual tree workspace");
    Rcpp::XPtr<UmapWorkspace> state(workspace);
    return state->gradient(Y, theta, n_threads, kernel)["force"];
  }
  MutualTree<UmapInteraction> tree(Y, kernel);
  if (gradient)
    return tree.evaluate<true>(theta, n_threads)["force"];
  return tree.evaluate<false>(theta, n_threads)["Z"];
}
