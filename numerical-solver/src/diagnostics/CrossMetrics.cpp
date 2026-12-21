#include "numerics/diagnostics/CrossMetrics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

CrossBalance crossBalance(const CrossState& s, const CrossStepper& stepper) {
  CrossBalance b;
  b.minV = s.cells.front().v;
  b.minRho = s.cells.front().rho;
  b.minP = s.cells.front().p;
  const auto u = stepper.velocitiesAtTime(s);
  for (std::size_t j = 0; j < s.nodes.size(); ++j) {
    b.momentum += s.nodeMass(j) * u[j];
    b.kinetic += 0.5 * s.nodeMass(j) * u[j] * u[j];
    if (j == s.cells.size())
      break;
    const auto& cell = s.cells[j];
    b.internal += cell.mass * cell.e;
    b.mass += cell.rho * (s.nodes[j + 1].x - s.nodes[j].x);
    b.minV = std::min(b.minV, cell.v);
    b.minRho = std::min(b.minRho, cell.rho);
    b.minP = std::min(b.minP, cell.p);
  }
  return b;
}

std::vector<CrossSample> crossProfile(const CrossState& s, const CrossStepper& stepper,
                                      const CrossProblem1D& problem, const CartesianMesh<1>& mesh) {
  const auto u = stepper.velocitiesAtTime(s);
  std::vector<CrossSample> profile;
  const double lo = s.nodes.front().x, hi = s.nodes.back().x;
  std::size_t first = 0;
  for (std::size_t i = 0; i < mesh.cellCount(); ++i) {
    const double a = mesh.faceCoordinate(0, i), b = mesh.faceCoordinate(0, i + 1);
    const double x = mesh.cellCenter(i)[0];
    const auto& outer = x < lo ? problem.left : problem.right;
    CrossSample sample{0, outer.velocity, outer.pressure};
    const double dl = std::max(0., std::min(b, lo) - a);
    const double dr = std::max(0., b - std::max(a, hi));
    double mass = dl * problem.left.density + dr * problem.right.density;
    double covered = dl + dr;
    while (first < s.cells.size() && s.nodes[first + 1].x <= a)
      ++first;
    for (auto k = first; k < s.cells.size() && s.nodes[k].x < b; ++k) {
      const double l = s.nodes[k].x, r = s.nodes[k + 1].x;
      const double length = std::min(b, r) - std::max(a, l);
      mass += s.cells[k].rho * length;
      covered += length;
      if (l <= x && x < r) {
        sample.u = u[k] + (u[k + 1] - u[k]) * (x - l) / (r - l);
        sample.p = s.cells[k].p;
      }
    }
    if (std::abs(covered - (b - a)) > 1e-10 * (b - a))
      throw std::runtime_error("Incomplete cross profile coverage");
    sample.rho = mass / (b - a);
    profile.push_back(sample);
  }
  return profile;
}
