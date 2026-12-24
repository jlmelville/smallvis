// BSD 3-Clause License
//
// Copyright (c) 2018, Pavlin Poličar
// Copyright (c) 2024, James Melville
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// * Redistributions of source code must retain the above copyright notice, this
//   list of conditions and the following disclaimer.
//
// * Redistributions in binary form must reproduce the above copyright notice,
//   this list of conditions and the following disclaimer in the documentation
//   and/or other materials provided with the distribution.
//
// * Neither the name of the copyright holder nor the names of its
//   contributors may be used to endorse or promote products derived from
//   this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

// The original smallvis quadtree was based on Pavlin Poličar's openTSNE.
// The flat layout and spatial query order are inspired by openTSNE PR 344:
// https://github.com/pavlin-policar/openTSNE/pull/344

#ifndef SMALLVIS_BH_H
#define SMALLVIS_BH_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace smallvis {

// Occupied cells in depth-first order. Each subtree covers a contiguous
// interval of nodes and a contiguous interval of rows in Morton order.
class QuadTree {
public:
  explicit QuadTree(const std::vector<double> &data)
      : order(data.size() / 2), rank(order.size()) {
    if (order.empty()) {
      return;
    }
    double min_x = data[0], max_x = data[0];
    double min_y = data[1], max_y = data[1];
    for (std::size_t i = 0; i < order.size(); ++i) {
      const double x = data[2 * i], y = data[2 * i + 1];
      if (!std::isfinite(x) || !std::isfinite(y)) {
        throw std::invalid_argument("Barnes-Hut coordinates must be finite");
      }
      min_x = std::min(min_x, x);
      max_x = std::max(max_x, x);
      min_y = std::min(min_y, y);
      max_y = std::max(max_y, y);
      order[i] = i;
    }
    nodes.reserve(2 * order.size());
    build(data, 0, order.size(),
          {(max_x + min_x) * 0.5, (max_y + min_y) * 0.5,
           std::max(max_x - min_x, max_y - min_y)});
    for (std::size_t i = 0; i < order.size(); ++i) {
      rank[order[i]] = i;
    }
  }

  std::size_t spatial_row(std::size_t i) const { return order[i]; }

  std::array<double, 2> center_of_mass() const {
    return nodes.empty() ? std::array<double, 2>{} : nodes.front().center;
  }

  template <typename Accumulate>
  void visit(const std::vector<double> &data, std::size_t row, double theta2,
             Accumulate &accumulate) const {
    const double x = data[2 * row], y = data[2 * row + 1];
    const auto pos = rank[row];
    for (std::size_t j = 0; j < nodes.size();) {
      const Node &node = nodes[j];
      const bool inside = pos >= node.first && pos < node.first + node.count;
      if (node.bucket != no_bucket) {
        for (const auto &point : buckets[node.bucket]) {
          const bool self = inside && point.x == x && point.y == y;
          const double dx = point.x - x, dy = point.y - y;
          accumulate(point.count - self, dx, dy, dx * dx + dy * dy);
        }
        ++j;
        continue;
      }

      const double dx = node.center[0] - x, dy = node.center[1] - y;
      const double d2 = dx * dx + dy * dy;
      // Always open an internal cell containing the query. A leaf may
      // represent multiple coincident rows, so remove just one copy.
      if (node.next == j + 1 || (!inside && node.length2 < d2 * theta2)) {
        accumulate(node.count - inside, dx, dy, d2);
        j = node.next;
      } else {
        ++j;
      }
    }
  }

private:
  static constexpr std::size_t no_bucket =
      std::numeric_limits<std::size_t>::max();
  struct Node {
    std::array<double, 2> center;
    double length2;
    std::size_t first, count, next;
    std::size_t bucket = no_bucket;
  };

  struct Box {
    double x, y, length;

    // SW, SE, NW, NE. Points on a dividing line go west or south.
    std::size_t quadrant(double px, double py) const {
      return (px > x) + 2 * (py > y);
    }

    Box child(std::size_t q) const {
      const double half = length * 0.5, offset = half * 0.5;
      return {x + (q % 2 == 0 ? -offset : offset),
              y + (q < 2 ? -offset : offset), half};
    }

    bool can_split(double ax, double ay, double bx, double by) const {
      if (!std::isfinite(length)) {
        return false;
      }
      const auto q = quadrant(ax, ay);
      if (q != quadrant(bx, by)) {
        return true;
      }
      // A child center must still move along at least one differing axis.
      const auto sub = child(q);
      return (ax != bx && sub.x != x) || (ay != by && sub.y != y);
    }
  };

  struct Point {
    double x, y;
    std::size_t count;
  };

  std::vector<Node> nodes;
  std::vector<std::size_t> order, rank;
  std::vector<std::vector<Point>> buckets;

  void build(const std::vector<double> &data, std::size_t first,
             std::size_t end, Box box) {
    const auto id = nodes.size();
    const double x = data[2 * order[first]], y = data[2 * order[first] + 1];
    nodes.push_back(
        {{x, y}, box.length * box.length, first, end - first, id + 1});

    // Insertion would first try to split at the first distinct point.
    // Coincident points before it enter the cell as a single group.
    auto distinct = first + 1;
    while (distinct < end && data[2 * order[distinct]] == x &&
           data[2 * order[distinct] + 1] == y) {
      ++distinct;
    }
    if (distinct == end) {
      return;
    }

    std::size_t counts[4] = {};
    counts[box.quadrant(x, y)] = distinct - first;
    // Use the same online mean in input order as the insertion tree.
    double mx = x, my = y;
    for (auto i = distinct; i < end; ++i) {
      const double px = data[2 * order[i]], py = data[2 * order[i] + 1];
      ++counts[box.quadrant(px, py)];
      mx += (px - mx) / (i - first + 1);
      my += (py - my) / (i - first + 1);
    }
    nodes[id].center = {mx, my};

    if (!box.can_split(x, y, data[2 * order[distinct]],
                       data[2 * order[distinct] + 1])) {
      // Distinct points at machine resolution still contribute separately.
      nodes[id].bucket = buckets.size();
      buckets.emplace_back();
      auto &points = buckets.back();
      points.push_back({x, y, distinct - first});
      for (auto i = distinct; i < end; ++i) {
        const double px = data[2 * order[i]], py = data[2 * order[i] + 1];
        const auto match =
            std::find_if(points.begin(), points.end(), [&](const Point &p) {
              return p.x == px && p.y == py;
            });
        if (match == points.end()) {
          points.push_back({px, py, 1});
        } else {
          ++match->count;
        }
      }
      return;
    }

    // A stable partition preserves the insertion order in every child.
    // The inverse permutation is scratch until construction finishes.
    std::size_t offset[4] = {first, first + counts[0],
                             first + counts[0] + counts[1], end - counts[3]};
    for (auto i = first; i < end; ++i) {
      const auto row = order[i];
      rank[offset[box.quadrant(data[2 * row], data[2 * row + 1])]++] = row;
    }
    std::copy(rank.begin() + first, rank.begin() + end, order.begin() + first);
    for (std::size_t q = 0; q < 4; ++q) {
      if (counts[q]) {
        build(data, offset[q] - counts[q], offset[q], box.child(q));
      }
    }
    // Recursive growth can reallocate nodes. Only retain the index.
    nodes[id].next = nodes.size();
  }
};
} // namespace smallvis

#endif // SMALLVIS_BH_H
