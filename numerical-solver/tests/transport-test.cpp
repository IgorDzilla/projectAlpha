#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "numerics/diagnostics/TransportMetrics.hpp"
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/methods/TransportUpwind.hpp"
#include "numerics/methods/fluxes/TransportFlux.hpp"
#include "numerics/problems/TransportProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

namespace {
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
void near(double actual, double expected) {
  if (!(std::abs(actual - expected) < 1e-12))
    throw std::runtime_error(std::to_string(actual) +
                             " != " + std::to_string(expected));
}
template <class F>
void rejects(F call) {
  try {
    call();
  } catch (const std::exception&) {
    return;
  }
  throw std::runtime_error("Expected failure");
}

using S = TransportScheme;
using L = TVDLimiter;
const TransportEquation1D model(1);
const CartesianMesh<1> mesh({0}, {0.2}, {5});
const std::array<double, 5> input{2, -1, 3, 4, 0};

struct Case {
  S scheme;
  L limiter;
  std::array<double, 5> expected;
  double quarter;
};
const Case cases[] = {
    {S::Upwind, L::Minmod, {1, .5, 1, 3.5, 2}, 2},
    {S::LaxFriedrichs, L::Minmod, {-.25, 2.25, .25, 2.25, 3.5}, .875},
    {S::LaxWendroff, L::Minmod, {1.625, -.375, 1.375, 4.125, 1.25}, 2.28125},
    {S::BeamWarming, L::Minmod, {.25, 1.125, .125, 3.875, 2.625}, 1.34375},
    {S::TVD, L::Minmod, {1, .5, .875, 3.625, 2}, 1.90625},
    {S::TVD, L::VanLeer, {1, .5, .8, 3.7, 2}, 1.85},
    {S::TVD, L::Superbee, {1, .5, .75, 3.75, 2}, 1.8125},
    {S::TVD, L::MC, {1, .5, .75, 3.75, 2}, 1.8125}};

void stencil(const Case& c) {
  State<1> initial(mesh, {"u"});
  for (std::size_t i = 0; i < 5; ++i) initial.component(0)[i] = input[i];
  auto solver = [&](double cfl) {
    return ExplicitSolver<1>(initial,
                             std::make_unique<TransportOperator1D>(
                                 mesh, model, cfl, c.scheme, c.limiter),
                             std::make_unique<ExplicitEuler<1>>(), 1);
  };
  auto half = solver(.5);
  near(half.maxTimeStep(), .1);
  half.step(.1);
  near(half.state().time(), .1);
  require(half.acceptedSteps() == 1, "step counter");
  auto shift = solver(1);
  shift.step(.2);
  auto quarter = solver(.5);
  quarter.step(.05);
  near(quarter.state().component(0)[2], c.quarter);
  TransportOperator1D op(mesh, model, .5, c.scheme, c.limiter);
  auto rates = initial.makeFields();
  op.evaluateForStep(initial, .1, rates);
  double sum = 0;
  for (std::size_t i = 0; i < 5; ++i) {
    near(initial.component(0)[i], input[i]);
    near(input[i] + .1 * rates[0][i], c.expected[i]);
    near(half.state().component(0)[i], c.expected[i]);
    near(shift.state().component(0)[i], input[(i + 4) % 5]);
    sum += half.state().component(0)[i];
  }
  near(sum, 8);
  RunOptions options;
  options.fixedStep = true;
  auto shortened = solver(.5);
  shortened.run(.15, {}, options);
  half.step(.05);
  require(shortened.acceptedSteps() == 2, "shortened step");
  for (std::size_t i = 0; i < 5; ++i)
    near(shortened.state().component(0)[i], half.state().component(0)[i]);
  auto periodic = solver(.5);
  transport::History history(.2);
  periodic.run(
      5,
      [&](const State<1>& state) {
        history.observe(state);
        near(history.samples().back().mass, 1.6);
        if (c.scheme == S::TVD)
          for (std::size_t i = 0; i < 5; ++i) {
            double u = state.component(0)[i];
            require(u >= -1 - 1e-12 && u <= 4 + 1e-12, "TVD bounds");
          }
      },
      options);
  near(history.samples().front().tv, 14);
  require(periodic.acceptedSteps() == 50, "spurious final step");
  initial.component(0).fill(-2);
  auto constant = solver(.5);
  constant.run(.35, {}, options);
  for (std::size_t i = 0; i < 5; ++i)
    near(constant.state().component(0)[i], -2);
}

void limiters() {
  using transport::limitedJump;
  const double half[] = {.5, 2. / 3, 1, .75}, twice[] = {1, 4. / 3, 2, 1.5};
  std::size_t k = 0;
  for (auto l : {L::Minmod, L::VanLeer, L::Superbee, L::MC}) {
    near(limitedJump(-1, 1, l), 0);
    near(limitedJump(0, 1, l), 0);
    near(limitedJump(1, 0, l), 0);
    near(limitedJump(1, 1, l), 1);
    near(limitedJump(.5, 1, l), half[k]);
    near(limitedJump(-2, -1, l), -twice[k++]);
    near(limitedJump(1e-300, 1e-300, l) / 1e-300, 1);
    for (double theta = .001; theta < 100; theta *= 1.1) {
      double v = limitedJump(theta, 1, l);
      require(v >= 0 && v <= std::min(2 * theta, 2.), "Sweby region");
    }
    // При смене знака поток даёт φ=0, при равных разностях φ=1.
    for (int phi : {0, 1})
      for (std::size_t i = 0; i < 5; ++i) {
        auto flux = [&](std::size_t j) {
          double cell = input[j], right = input[(j + 1) % 5];
          return transport::tvdFlux(model, phi ? 2 * cell - right : right, cell,
                                    right, .5, l);
        };
        near(input[i] + .5 * (flux((i + 4) % 5) - flux(i)),
             cases[2 * phi].expected[i]);
      }
  }
}

void profiles() {
  const auto sine = TransportProblem1D::sine();
  const double pi = std::acos(-1);
  for (std::size_t n : {20, 40, 80, 160, 320}) {
    const double dx = 1. / n;
    CartesianMesh<1> grid({0}, {dx}, {n});
    for (double t : {0., .25, 1.}) {
      auto u = sine.exactAverage(grid, model, t);
      for (std::size_t i = 0; i < n; ++i)
        near(u[i], std::sin(2 * pi * ((i + .5) * dx - t)) * std::sin(pi * dx) /
                       (pi * dx));
    }
  }
  const auto composite = TransportProblem1D::composite();
  for (std::size_t n : {100, 400}) {
    CartesianMesh<1> grid({0}, {1. / n}, {n});
    auto shifted =
        composite.exactAverage(grid, TransportEquation1D(2), .4 + .25 / n);
    near(shifted[0], 1);
    near(shifted[n / 10], .5);
    near(shifted[9 * n / 10], .5);
    transport::History history(1. / n);
    history.observe(composite.initialState(grid));
    near(history.samples().front().mass, .45);
  }
  auto u = sine.initialState(mesh, 2);
  auto exact = sine.exactAverage(mesh, model, 0);
  near(transport::error(u.component(0), exact, .2).l1, 0);
  u.component(0)[2] += 3;
  const auto e = transport::error(u.component(0), exact, .2);
  near(e.l1, .6);
  near(e.linf, 3);
  transport::History history(.2);
  u.component(0).fill(0);
  for (double peak : {2., 1.5, 1.25}) {
    u.component(0)[0] = peak;
    history.observe(u);
    if (peak == 2) near(history.maxGrowth(), 0);
  }
  near(history.maxGrowth(), -.5);
  require(history.maxStep() == 2, "TV step");
}

void validation() {
  rejects([] { TransportEquation1D invalid(0); });
  rejects([] { TransportEquation1D invalid(-1); });
  rejects([] {
    TransportEquation1D invalid(std::numeric_limits<double>::infinity());
  });
  rejects([] { TransportUpwind1D invalid(mesh, model, 1.01); });
  TransportUpwind1D up(mesh, TransportEquation1D(2), .5);
  State<1> u(mesh, {"u"});
  auto rates = u.makeFields();
  up.evaluate(u, rates);
  near(up.maxExplicitEulerStep(u), .05);
  CartesianMesh<1> other({0}, {.2}, {5});
  rejects([&] { up.validate(State<1>(other, {"u"})); });
  rejects([&] { up.validate(State<1>(mesh, {"u", "v"})); });
  rejects([&] { up.validate(State<1>(mesh, {"v"})); });
  rejects([&] {
    up.validate(State<1>(mesh, {"u"}, 0, FieldLocation::CellCenter));
  });
  TransportOperator1D lf(mesh, model, .5, S::LaxFriedrichs);
  rejects([&] { lf.evaluate(u, rates); });
  rejects([&] { lf.evaluateForStep(u, 0, rates); });
  rejects([&] { lf.evaluateForStep(u, .11, rates); });
  auto wrong = State<1>(other, {"u"}).makeFields();
  rejects([&] { up.evaluate(u, wrong); });
  u.component(0)[1] = std::numeric_limits<double>::quiet_NaN();
  rejects([&] { up.validate(u); });
}
}  // namespace

int main() {
  try {
    for (const auto& c : cases) stencil(c);
    limiters();
    profiles();
    validation();
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
