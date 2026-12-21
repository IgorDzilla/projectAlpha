#include "numerics/problems/CrossProblem1D.hpp"

#include <cmath>
#include <stdexcept>

CrossState CrossProblem1D::initialState() const {
  gas.validate(left);
  gas.validate(right);
  if (cells < 2 || !(xMin < discontinuity && discontinuity < xMax) || !std::isfinite(xMax - xMin))
    throw std::invalid_argument("Invalid cross mesh or discontinuity");
  const double dx = (xMax - xMin) / cells;
  const double index = (discontinuity - xMin) / dx;
  if (!std::isfinite(index) || std::abs(index - std::round(index)) > 1e-10 ||
      std::round(index) < 1 || std::round(index) >= cells)
    throw std::invalid_argument("Cross requires a discontinuity at an interior node");
  const auto split = static_cast<std::size_t>(std::round(index));
  CrossState s;
  for (std::size_t j = 0; j <= cells; ++j) {
    double u = j < split ? left.velocity : right.velocity;
    if (j == split)
      u = 0.5 * left.velocity + 0.5 * right.velocity;
    if ((j == 0 || j == cells) && boundary == CrossBoundary::Wall)
      u = 0;
    s.nodes.push_back({j == cells ? xMax : xMin + j * dx, u});
    if (j == 0)
      continue;
    const auto& w = j <= split ? left : right;
    const double m = (s.nodes[j].x - s.nodes[j - 1].x) * w.density;
    const double e = w.pressure / ((gas.gamma() - 1) * w.density);
    if (!(m > 0 && e > 0) || !std::isfinite(m + e) || !std::isfinite(1 / w.density))
      throw std::invalid_argument("Invalid initial cell mass or energy");
    s.cells.push_back({m, 1 / w.density, w.density, e, w.pressure, 0});
  }
  return s;
}
