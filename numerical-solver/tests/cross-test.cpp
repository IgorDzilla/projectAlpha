#include "numerics/diagnostics/CrossMetrics.hpp"
#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void check(bool value, const char* message) {
  if (!value)
    throw std::runtime_error(message);
}

void near(double value, double expected, double tolerance = 1e-12) {
  if (!(std::abs(value - expected) <= tolerance)) {
    std::cerr << "Expected " << expected << ", got " << value << '\n';
    throw std::runtime_error("cross mismatch");
  }
}

CrossProblem1D sod() { return {EulerEquations{}, {1, 0, 1}, {0.125, 0, 0.1}, 0, 1, 0.5, 2}; }

void firstStep() {
  auto p = sod();
  CrossStepper method(p, {});
  auto s = method.initialState();
  near(s.cells[0].mass, 0.5);
  near(s.cells[1].mass, 0.0625);
  near(s.nodeMass(0), 0.25);
  near(s.nodeMass(1), 0.28125);
  near(s.nodeMass(2), 0.03125);
  near(method.timeStep(s), 0.4 * 0.5 / std::sqrt(1.4));
  const auto step = method.advance(s, 0.01);
  near(s.nodes[1].u, 0.005 * 0.9 / 0.28125);
  near(s.nodes[1].x, 0.50016);
  near(s.cells[0].v, 1.00032);
  near(s.cells[0].e, (2.5 - 0.5 * 0.00032) / (1 + 0.2 * 0.00032 / 1.00032));
  near(crossBalance(s, method).momentum, step.impulse);
  const double u = s.nodes[1].u;
  const double a = (s.cells[0].p - s.cells[1].p) / s.nodeMass(1);
  near(method.velocitiesAtTime(s)[1], u + 0.005 * a);
  method.advance(s, 0.011);
  near(s.nodes[1].u, u + 0.0055 * a);
  near(s.dt, 0.001);
  check(s.time == 0.011, "short final step");
}

void viscosity() {
  const auto p = sod();
  const auto a = p.initialState().cells[1];
  CrossStepper linear(p, {CrossEnergy::Internal, 0.4, 0.3, 0});
  CrossStepper square(p, {CrossEnergy::Internal, 0.4, 0, 2});
  CrossStepper both(p, {CrossEnergy::Internal, 0.4, 0.3, 2});
  near(both.viscosity(a, -1), 0);
  near(both.viscosity(a, 0), 0);
  near(linear.viscosity(a, 1), 0.125 * 0.3 * std::sqrt(1.4 * 0.1 / 0.125));
  near(square.viscosity(a, 1), 0.25);
  near(both.viscosity(a, 2), 2 * linear.viscosity(a, 1) + 4 * square.viscosity(a, 1));
  near(both.viscosity(a, 3 - 2), both.viscosity(a, 7 - 6));
}

void motion(CrossEnergy form) {
  auto p = sod();
  p.cells = 20;
  for (double speed : {0., 2.}) {
    p.left.velocity = speed;
    p.right = p.left;
    CrossStepper method(p, {form, 0.4, 0.3, 2});
    auto s = method.initialState();
    while (s.time < 0.03)
      method.advance(s, 0.03);
    for (std::size_t j = 0; j < s.nodes.size(); ++j) {
      near(s.nodes[j].x, j * 0.05 + speed * 0.03);
      near(s.nodes[j].u, speed);
    }
    const auto profile = crossProfile(s, method, p, CartesianMesh<1>({0}, {0.025}, {40}));
    for (const auto& cell : profile)
      near(cell.rho, 1);
  }
  CrossStepper method(p, {form});
  auto s = method.initialState();
  for (auto& node : s.nodes)
    node.u = node.x;
  method.advance(s, 0.001);
  near(s.cells[10].v, 1.001);
  check(s.cells[10].e < 2.5, "expansion must cool");
}

void balances(CrossEnergy form, CrossBoundary boundary) {
  auto p = sod();
  p.cells = 20;
  p.boundary = boundary;
  if (boundary == CrossBoundary::Pressure)
    p.left.velocity = p.right.velocity = 0.2;
  CrossStepper method(p, {form, 0.3, 0.3, 2});
  auto s = method.initialState();
  const auto initial = crossBalance(s, method);
  double work = 0, impulse = 0;
  while (s.time < 0.09) {
    auto step = method.advance(s, 0.09);
    work += step.work;
    impulse += step.impulse;
    const auto b = crossBalance(s, method);
    near(b.mass, initial.mass);
    near(b.momentum - initial.momentum, impulse, 1e-10);
    if (form != CrossEnergy::Internal) {
      near(b.energy() - initial.energy(), work, 1e-10);
      check(step.iterations > 0 && step.residual <= 1e-12, "iteration convergence");
    }
    for (std::size_t i = 0; i < p.cells; ++i)
      near(s.cells[i].rho * (s.nodes[i + 1].x - s.nodes[i].x), s.cells[i].mass);
  }
  if (boundary == CrossBoundary::Wall)
    near(work, 0);
  else
    near(work, 0.09 * 0.2 * 0.9, 1e-7);
}

void rollback() {
  const auto p = sod();
  CrossOptions options;
  options.maxRetries = 0;
  CrossStepper method(p, options);
  auto s = method.initialState();
  s.nodes[1].u = 10;
  bool rejected = false;
  try {
    method.advance(s, 0.1);
  } catch (const std::runtime_error&) {
    rejected = true;
  }
  check(rejected, "expected node crossing");
  near(s.time, 0);
  near(s.dt, 0);
  near(s.nodes[1].u, 10);
  near(s.nodes[1].x, 0.5);
  near(s.cells[0].p, 1);
  CrossStepper retry(p, {});
  const auto info = retry.advance(s, 0.1);
  check(info.retries > 0 && s.dt < 0.05, "reduced step");
  near(s.nodes[1].u, 10 + 0.5 * s.dt * 0.9 / 0.28125);

  options.energy = CrossEnergy::Weighted;
  options.maxIterations = 1;
  CrossStepper implicit(p, options);
  s = implicit.initialState();
  rejected = false;
  try {
    implicit.advance(s, 0.01);
  } catch (const std::runtime_error&) {
    rejected = true;
  }
  check(rejected && s.time == 0, "iteration failure must not change state");
}

void remap() {
  auto p = sod();
  CrossStepper stepper(p, {});
  auto s = stepper.initialState();
  const CartesianMesh<1> mesh({0}, {1. / 3}, {3});
  const auto v = crossProfile(s, stepper, p, mesh);
  near(v[0].rho, 1);
  near(v[1].rho, 0.5625);
  near(v[2].rho, 0.125);
  stepper.advance(s, 0.01);
  const auto w = crossProfile(s, stepper, p, mesh);
  near((w[0].rho + w[1].rho + w[2].rho) / 3, 0.5625);
  for (double end : {0.2, 0.012}) {
    if (end == 0.012) {
      p.left.pressure = 1000;
      p.right = {1, 0, 0.01};
    }
    const auto waves = ExactEulerRiemannSolver{}.solve(p.left, p.right);
    check(p.discontinuity + end * waves.leftWave.headSpeed > 0 &&
              p.discontinuity + end * waves.rightWave.headSpeed < 1,
          "waves reached boundary");
  }
}
} // namespace

int main() {
  firstStep();
  viscosity();
  rollback();
  remap();
  for (auto form : {CrossEnergy::Internal, CrossEnergy::Total, CrossEnergy::Weighted}) {
    motion(form);
    balances(form, CrossBoundary::Pressure);
    balances(form, CrossBoundary::Wall);
  }
}
