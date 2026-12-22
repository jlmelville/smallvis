#include "threads.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

#include <Rcpp.h>

// All-pairs Dijkstra on the undirected graph returned by knn_dist().
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix geodesic_distances_cpp(const Rcpp::NumericMatrix &graph,
                                           int n_threads) {
  const int n = graph.ncol();
  if (graph.nrow() != n || n_threads < 0) {
    Rcpp::stop("Expected a square graph and a nonnegative thread count");
  }

  // Zero-weight edges connect duplicates. Only +Inf means no edge.
  using Edge = std::pair<double, int>;
  std::vector<std::vector<Edge>> edges(n);
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const double weight = graph(i, j);
      if (!(weight >= 0)) {
        Rcpp::stop("Geodesic distances require nonnegative edge weights");
      }
      if (i != j && std::isfinite(weight)) {
        edges[j].emplace_back(weight, i);
      }
    }
  }

  Rcpp::NumericMatrix result(n, n);
  double *out = result.begin();
  // Workers share the graph but own their queues and output columns.
  auto block = [&](std::size_t begin, std::size_t end, std::size_t) {
    std::priority_queue<Edge, std::vector<Edge>, std::greater<Edge>> queue;
    for (std::size_t source = begin; source < end; ++source) {
      double *dist = out + source * n;
      std::fill_n(dist, n, std::numeric_limits<double>::infinity());
      dist[source] = 0;
      queue.emplace(0, source);
      while (!queue.empty()) {
        const auto [distance, vertex] = queue.top();
        queue.pop();
        if (distance > dist[vertex]) {
          continue;
        }
        for (const auto &[weight, next] : edges[vertex]) {
          const double candidate = distance + weight;
          if (candidate < dist[next]) {
            dist[next] = candidate;
            queue.emplace(candidate, next);
          }
        }
      }
    }
  };
  smallvis::parallel_for(n, n_threads, block);

  // Summing a path in reverse can round differently. Keep exact symmetry.
  for (int j = 0; j < n; ++j) {
    for (int i = j + 1; i < n; ++i) {
      result(i, j) = result(j, i);
    }
  }
  return result;
}
