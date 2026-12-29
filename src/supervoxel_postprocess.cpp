#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <unordered_map>
#include <vector>

namespace {
struct Cell {
  std::int64_t x, y;
  bool operator==(const Cell& other) const { return x == other.x && y == other.y; }
};
struct CellHash {
  std::size_t operator()(const Cell& c) const {
    std::size_t a = std::hash<std::int64_t>{}(c.x);
    std::size_t b = std::hash<std::int64_t>{}(c.y);
    return a ^ (b + 0x9e3779b9U + (a << 6) + (a >> 2));
  }
};
struct Node { Cell cell; int owner; };
std::int64_t cell_coordinate(double value, double size) {
  double cell = std::floor(value / size);
  // Stay inside the exact-integer range of double; neighboring-cell additions are safe.
  if (!std::isfinite(cell) || std::abs(cell) > 9007199254740990.0)
    Rcpp::stop("Coordinates exceed the supported cell-index range.");
  return static_cast<std::int64_t>(cell);
}
void validate(const Rcpp::NumericVector& x, const Rcpp::NumericVector& y,
              const Rcpp::NumericVector& z, const Rcpp::IntegerVector& ids) {
  if (x.size() != y.size() || x.size() != z.size() || x.size() != ids.size())
    Rcpp::stop("Coordinates and labels must have equal lengths.");
  for (R_xlen_t i = 0; i < ids.size(); ++i) {
    if (ids[i] != NA_INTEGER && ids[i] > 0 &&
        (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !std::isfinite(z[i])))
      Rcpp::stop("Labeled points must have finite XYZ coordinates.");
  }
}
}

// Registered directly, following the existing allometric backend convention.
RcppExport SEXP cpp_supervoxel_edge_cleanup(SEXP xs, SEXP ys, SEXP zs, SEXP labels,
                                           SEXP cell_size_s, SEXP max_neighbors_s) {
  BEGIN_RCPP
  Rcpp::NumericVector x(xs), y(ys), z(zs);
  Rcpp::IntegerVector ids(labels), out = Rcpp::clone(ids);
  validate(x, y, z, ids);
  const double cell_size = Rcpp::as<double>(cell_size_s);
  const int max_neighbors = Rcpp::as<int>(max_neighbors_s);
  if (!std::isfinite(cell_size) || cell_size <= 0 || max_neighbors < 0 || max_neighbors > 8)
    Rcpp::stop("Invalid edge-cleanup parameters.");
  using Owners = std::unordered_map<int, std::size_t>;
  std::unordered_map<Cell, Owners, CellHash> cells;
  std::vector<Node> nodes;
  const std::size_t missing = std::numeric_limits<std::size_t>::max();
  std::vector<std::size_t> point_node(ids.size(), missing);
  std::unordered_map<int, std::pair<double, std::size_t>> apex;
  for (R_xlen_t i = 0; i < ids.size(); ++i) {
    if (i % 100000 == 0) Rcpp::checkUserInterrupt();
    if (ids[i] == NA_INTEGER || ids[i] <= 0) continue;
    Cell cell{cell_coordinate(x[i], cell_size), cell_coordinate(y[i], cell_size)};
    Owners& owners = cells[cell];
    auto found = owners.find(ids[i]);
    std::size_t node;
    if (found == owners.end()) {
      node = nodes.size(); nodes.push_back(Node{cell, ids[i]}); owners.emplace(ids[i], node);
    } else node = found->second;
    point_node[i] = node;
    auto top = apex.find(ids[i]);
    if (top == apex.end() || z[i] > top->second.first)
      apex[ids[i]] = std::make_pair(z[i], node);
  }
  std::vector<bool> cut(nodes.size(), false);
  for (std::size_t j = 0; j < nodes.size(); ++j) {
    if (j % 100000 == 0) Rcpp::checkUserInterrupt();
    const Node& node = nodes[j];
    if (apex.at(node.owner).second == j) continue;
    bool contested = cells.at(node.cell).size() > 1;
    int same = 0;
    for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
      if (dx == 0 && dy == 0) continue;
      auto neighbor = cells.find(Cell{node.cell.x + dx, node.cell.y + dy});
      if (neighbor == cells.end()) continue;
      if (neighbor->second.find(node.owner) != neighbor->second.end()) ++same;
      else contested = true;
    }
    cut[j] = contested && same <= max_neighbors;
  }
  for (R_xlen_t i = 0; i < ids.size(); ++i)
    if (point_node[i] != missing && cut[point_node[i]]) out[i] = NA_INTEGER;
  return out;
  END_RCPP
}

RcppExport SEXP cpp_supervoxel_split_crowns(SEXP xs, SEXP ys, SEXP zs, SEXP labels,
    SEXP separation_s, SEXP height_ratio_s, SEXP saddle_drop_s, SEXP crown_points_s,
    SEXP support_radius_s, SEXP peak_points_s, SEXP support_depth_s,
    SEXP saddle_width_s, SEXP saddle_fraction_s, SEXP saddle_points_s) {
  BEGIN_RCPP
  Rcpp::NumericVector x(xs), y(ys), z(zs), fractions(saddle_fraction_s);
  Rcpp::IntegerVector ids(labels), out = Rcpp::clone(ids);
  validate(x, y, z, ids);
  double separation = Rcpp::as<double>(separation_s), ratio = Rcpp::as<double>(height_ratio_s);
  double drop = Rcpp::as<double>(saddle_drop_s), support_radius = Rcpp::as<double>(support_radius_s);
  double depth = Rcpp::as<double>(support_depth_s), width = Rcpp::as<double>(saddle_width_s);
  int min_crown = Rcpp::as<int>(crown_points_s), min_peak = Rcpp::as<int>(peak_points_s);
  int min_saddle = Rcpp::as<int>(saddle_points_s);
  if (!std::isfinite(separation) || separation <= 0 || !std::isfinite(ratio) || ratio <= 0 || ratio > 1 ||
      !std::isfinite(drop) || drop < 0 || !std::isfinite(support_radius) || support_radius <= 0 ||
      !std::isfinite(depth) || depth < 0 || !std::isfinite(width) || width <= 0 ||
      min_crown < 1 || min_peak < 1 || min_saddle < 1 || fractions.size() != 2 ||
      !std::isfinite(fractions[0]) || !std::isfinite(fractions[1]) ||
      fractions[0] <= 0 || fractions[0] >= fractions[1] || fractions[1] >= 1)
    Rcpp::stop("Invalid crown-splitting parameters.");
  // Ordered, sparse groups preserve the verified ascending-label split order.
  std::map<int, std::vector<R_xlen_t>> groups;
  int last = 0;
  for (R_xlen_t i = 0; i < ids.size(); ++i) if (ids[i] != NA_INTEGER && ids[i] > 0) {
    groups[ids[i]].push_back(i); last = std::max(last, ids[i]);
  }
  for (const auto& entry : groups) {
    Rcpp::checkUserInterrupt();
    const auto& g = entry.second;
    if (g.size() < static_cast<std::size_t>(min_crown)) continue;
    R_xlen_t a = g.front();
    for (R_xlen_t i : g) if (z[i] > z[a]) a = i;
    auto dist = [&](R_xlen_t i, R_xlen_t j) {
      double dx = x[i] - x[j], dy = y[i] - y[j]; return dx * dx + dy * dy;
    };
    R_xlen_t b = -1;
    for (R_xlen_t i : g)
      if (dist(i, a) >= separation * separation && (b < 0 || z[i] > z[b])) b = i;
    if (b < 0 || z[b] < ratio * z[a]) continue;
    double span = dist(a, b), saddle = -std::numeric_limits<double>::infinity();
    int near_a = 0, near_b = 0, between = 0;
    for (R_xlen_t i : g) {
      double t = ((x[i] - x[a]) * (x[b] - x[a]) + (y[i] - y[a]) * (y[b] - y[a])) / span;
      if (t > fractions[0] && t < fractions[1] && dist(i, a) - t * t * span < width * width) {
        ++between; saddle = std::max(saddle, z[i]);
      }
      if (dist(i, b) < support_radius * support_radius && z[i] >= z[b] - depth) ++near_b;
      if (dist(i, a) < support_radius * support_radius && z[i] >= z[a] - depth) ++near_a;
    }
    if (between < min_saddle || z[b] - saddle < drop || near_a < min_peak || near_b < min_peak) continue;
    if (last == std::numeric_limits<int>::max()) Rcpp::stop("No integer tree ID remains for the split crown.");
    ++last;
    for (R_xlen_t i : g) if (dist(i, b) < dist(i, a)) out[i] = last;
  }
  return out;
  END_RCPP
}
