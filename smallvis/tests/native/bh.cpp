// Run from the package root with
// c++ -std=c++17 -pthread tests/native/bh.cpp -o /tmp/smallvis-bh
// /tmp/smallvis-bh
#include "../../src/bh.h"
#include <cassert>
#include <limits>

// Check the represented mass rather than assuming a particular tree shape.
void check_counts(const std::vector<double> &data) {
  const smallvis::QuadTree tree(data);
  const auto n = data.size() / 2;
  std::vector<bool> seen(n);
  for (std::size_t j = 0; j < n; ++j) {
    const auto i = tree.spatial_row(j);
    assert(i < n && !seen[i]);
    seen[i] = true;
    for (double theta2 : {0.0, 0.25, 100.0}) {
      std::size_t total = 0;
      auto add = [&](std::size_t count, double, double, double) {
        total += count;
      };
      tree.visit(data, i, theta2, add);
      assert(total == n - 1);
    }
  }
}

void check_traversal() {
  // Duplicate SW rows straddle other quadrants in input order. Both
  // (-2, -2) and (0, 0) lie on subdivision boundaries.
  const std::vector<double> data = {4, 4,  -4, -4, 4,  -4, -4,
                                    4, -2, -2, -4, -4, 0,  0};
  const smallvis::QuadTree tree(data);
  const std::size_t expected[] = {1, 5, 4, 6, 2, 3, 0};
  for (std::size_t j = 0; j < data.size() / 2; ++j) {
    assert(tree.spatial_row(j) == expected[j]);
  }
  // From NE the entire SW subtree is one summary. From SW the same
  // internal cells must open even at a permissive opening angle.
  std::vector<std::size_t> masses;
  auto add = [&](std::size_t count, double dx, double dy, double) {
    if (count == 4) {
      assert(dx == -6.5 && dy == -6.5);
    }
    masses.push_back(count);
  };
  tree.visit(data, 0, 100, add);
  assert((masses == std::vector<std::size_t>{4, 1, 1, 0}));
  masses.clear();
  tree.visit(data, 1, 100, add);
  assert((masses == std::vector<std::size_t>{1, 1, 1, 1, 1, 1}));
}

int main() {
  check_traversal();
  check_counts({0, 0});
  check_counts({0, 0, 0, 0, 0, 0, 2, 1, -3, 4, 1, -2});
  check_counts({-1, 0, 1, 0, 0, 0, 3, 1});
  // More occupied levels than the initial allocation.
  check_counts({0, 0, 0x1p-120, 0, 0x1p-115, 0, 1, 0});
  const double largest = std::numeric_limits<double>::max();
  check_counts({-largest, 0, largest, 0, 0, 0});
  const double eps = std::numeric_limits<double>::epsilon();
  check_counts({1 + eps, 0, 1 + 2 * eps, 0, 1 + eps, 0});
  // Exercise bucket destruction during exception unwinding as well as success.
  try {
    smallvis::QuadTree tree({1 + eps, 0, 1 + 2 * eps, 0});
    throw std::runtime_error("unwind tree");
  } catch (const std::runtime_error &) {
  }
  for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                     std::numeric_limits<double>::infinity()}) {
    try {
      smallvis::QuadTree tree({0, 0, bad, 1});
      assert(false);
    } catch (const std::invalid_argument &) {
    }
  }
}
