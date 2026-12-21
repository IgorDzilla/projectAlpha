#include "numerics/integrators/CrossStepper.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
struct Rejected : std::runtime_error {
  using std::runtime_error::runtime_error;
};

void requirePositive(double value, std::size_t i, const char* field) {
  if (!(value > 0) || !std::isfinite(value))
    throw Rejected("cell " + std::to_string(i) + ": invalid " + field);
}

double kinetic(double a, double b) { return 0.25 * (a * a + b * b); }

double relativeChange(double a, double b) {
  return std::abs(a - b) / std::max({1.0, std::abs(a), std::abs(b)});
}
} // namespace

CrossStepper::CrossStepper(const CrossProblem1D& problem, CrossOptions options)
    : problem_(problem), options_(options) {
  if (!(options.cfl > 0 && options.cfl <= 1) || !(options.nu1 >= 0 && options.nu2 >= 0) ||
      !std::isfinite(options.nu1 + options.nu2) ||
      !(options.tolerance > 0 && options.tolerance < 1) || !options.maxIterations)
    throw std::invalid_argument("Invalid cross CFL, viscosity or iteration settings");
}

CrossState CrossStepper::initialState() const {
  auto s = problem_.initialState();
  updateViscosity(s);
  return s;
}

// CHECK: ART_VISC
double CrossStepper::viscosity(const CrossCell& cell, double jump) const {
  const double d = std::max(0.0, jump);
  if (d == 0)
    return 0;
  const double c = problem_.gas.soundSpeed({cell.rho, 0, cell.p});
  return cell.rho * (options_.nu1 * c * d + options_.nu2 * d * d);
}

void CrossStepper::updateViscosity(CrossState& s) const {
  for (std::size_t i = 0; i < s.cells.size(); ++i) {
    auto& cell = s.cells[i];
    cell.q = viscosity(cell, s.nodes[i].u - s.nodes[i + 1].u);
    requirePositive(cell.pressure(), i, "p+q");
  }
}

double CrossStepper::force(const CrossState& s, std::size_t j) const {
  if (j == 0 || j == s.cells.size()) {
    if (problem_.boundary == CrossBoundary::Wall)
      return 0;
    return j == 0 ? problem_.left.pressure - s.cells.front().pressure()
                  : s.cells.back().pressure() - problem_.right.pressure;
  }
  return s.cells[j - 1].pressure() - s.cells[j].pressure();
}

std::vector<double> CrossStepper::velocitiesAtTime(const CrossState& s) const {
  std::vector<double> u(s.nodes.size());
  for (std::size_t j = 0; j < u.size(); ++j) {
    u[j] = s.nodes[j].u;
    if (options_.energy != CrossEnergy::Weighted)
      u[j] += 0.5 * s.dt * force(s, j) / s.nodeMass(j);
  }
  return u;
}

double CrossStepper::timeStep(const CrossState& s) const {
  double limit = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < s.cells.size(); ++i) {
    const auto& cell = s.cells[i];
    const double c = problem_.gas.soundSpeed({cell.rho, 0, cell.p});
    const double d = std::max(0.0, s.nodes[i].u - s.nodes[i + 1].u);
    // Вязкостное ограничение исходного CrossSolver. Для q0 остаётся dx/c.
    const double b = options_.nu1 * c + 2 * options_.nu2 * d;
    limit = std::min(limit, cell.mass * cell.v / (std::hypot(c, b) + b));
  }
  return options_.cfl * limit;
}

// CHECK: CROSS_STEP
void CrossStepper::attempt(const CrossState& old, CrossState& next, CrossStep& info) const {
  const auto n = old.cells.size();
  const double dt = next.dt, gm = problem_.gas.gamma() - 1;
  const bool weighted = options_.energy == CrossEnergy::Weighted;
  const bool total = options_.energy == CrossEnergy::Total;
  const auto u0 = velocitiesAtTime(old);
  std::vector<double> speed(n + 1), u1(n + 1), flux(n + 1), pressure(n);
  for (std::size_t i = 0; i < n; ++i)
    pressure[i] = old.cells[i].pressure();

  // Неизвестные итераций — средние по времени P. Остальные поля
  // восстанавливаются из них, каждый раз от того же принятого слоя.
  for (unsigned k = 0; k < options_.maxIterations; ++k) {
    auto nodePressure = [&](std::size_t j) {
      if (j == 0)
        return problem_.left.pressure;
      if (j == n)
        return problem_.right.pressure;
      return 0.5 * (pressure[j - 1] + pressure[j]);
    };
    for (std::size_t j = 0; j <= n; ++j) {
      auto& node = next.nodes[j];
      const double left = j ? pressure[j - 1] : problem_.left.pressure;
      const double right = j < n ? pressure[j] : problem_.right.pressure;
      u1[j] = u0[j] + dt * (left - right) / old.nodeMass(j);
      if ((j == 0 || j == n) && problem_.boundary == CrossBoundary::Wall)
        u1[j] = 0;
      if (weighted) {
        node.u = u1[j];
        speed[j] = 0.5 * (u0[j] + node.u);
      } else {
        const double tau = 0.5 * (old.dt + dt);
        node.u = old.nodes[j].u + tau * force(old, j) / old.nodeMass(j);
        speed[j] = node.u;
      }
      node.x = old.nodes[j].x + dt * speed[j];
      if (!std::isfinite(node.x) || !std::isfinite(node.u) || !std::isfinite(u1[j]))
        throw Rejected("invalid node " + std::to_string(j));
      // Для потока полной энергии берём полусумму целых скоростей:
      // (u1²-u0²)/2 = (u1-u0)·(u1+u0)/2.
      flux[j] = nodePressure(j) * (total ? 0.5 * (u0[j] + u1[j]) : speed[j]);
    }

    for (std::size_t i = 0; i < n; ++i) {
      const auto& a = old.cells[i];
      auto& b = next.cells[i];
      b.v = (next.nodes[i + 1].x - next.nodes[i].x) / a.mass;
      requirePositive(b.v, i, "V (node crossing)");
      b.rho = 1 / b.v;
      requirePositive(b.rho, i, "density");
      const double dv = b.v - a.v;

      // CHECK: CROSS_ENERGY
      switch (options_.energy) {
      case CrossEnergy::Internal: {
        const double denominator = 1 + gm * dv / (2 * b.v);
        requirePositive(denominator, i, "energy denominator");
        b.e = (a.e - (0.5 * a.p + a.q) * dv) / denominator;
        break;
      }
      case CrossEnergy::Total: {
        const double E = a.e + kinetic(u0[i], u0[i + 1]) + dt * (flux[i] - flux[i + 1]) / a.mass;
        b.e = E - kinetic(u1[i], u1[i + 1]);
        break;
      }
      case CrossEnergy::Weighted:
        // Та же ΔV через скорости. Вычитание близких координат при
        // сильном сжатии иначе портит баланс работы и кинетической энергии.
        b.e = a.e - pressure[i] * dt * (speed[i + 1] - speed[i]) / a.mass;
        break;
      }
      requirePositive(b.e, i, "specific internal energy");
      b.p = gm * b.e / b.v;
      requirePositive(b.p, i, "pressure");
    }
    updateViscosity(next);
    if (!weighted && !total)
      break;
    info.iterations = k + 1;
    info.residual = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const double target = 0.5 * (old.cells[i].pressure() + next.cells[i].pressure());
      info.residual = std::max(info.residual, relativeChange(target, pressure[i]));
      pressure[i] = target;
    }
    if (info.residual <= options_.tolerance)
      break;
    if (info.iterations == options_.maxIterations)
      throw Rejected("pressure iterations did not converge");
  }
  info.work = dt * (flux.front() - flux.back());
  if (problem_.boundary == CrossBoundary::Pressure) {
    info.impulse = dt * (problem_.left.pressure - problem_.right.pressure);
  } else {
    auto wallPressure = [&](std::size_t i) {
      return 0.5 * (old.cells[i].pressure() + next.cells[i].pressure());
    };
    info.impulse = dt * (wallPressure(0) - wallPressure(n - 1));
  }
}

CrossStep CrossStepper::advance(CrossState& s, double endTime) const {
  if (!(endTime > s.time) || !std::isfinite(endTime))
    throw std::invalid_argument("Invalid end time");
  const double remaining = endTime - s.time;
  double dt = std::min(timeStep(s), remaining);
  CrossState next = s;
  for (unsigned retries = 0;; ++retries) {
    if (!(dt > 0) || s.time + dt == s.time) {
      const auto it = std::min_element(
          s.cells.begin(), s.cells.end(),
          [](const CrossCell& a, const CrossCell& b) { return a.mass * a.v < b.mass * b.v; });
      throw std::runtime_error("Time step too small at narrowest cell " +
                               std::to_string(it - s.cells.begin()));
    }
    next.dt = dt;
    next.time = dt == remaining ? endTime : s.time + dt;
    CrossStep info;
    info.retries = retries;
    try {
      attempt(s, next, info);
      s = std::move(next);
      return info;
    } catch (const Rejected& error) {
      if (retries == options_.maxRetries || s.time + dt * 0.5 == s.time)
        throw std::runtime_error(std::string(error.what()) + " after " + std::to_string(retries) +
                                 " retries");
      dt *= 0.5;
    }
  }
}
