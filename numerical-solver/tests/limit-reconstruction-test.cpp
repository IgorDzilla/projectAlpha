#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/methods/TransportOperator.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/problems/TransportProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

using namespace reconstruction;

namespace {
void require(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

void same(const std::vector<double>& actual, const std::vector<double>& expected,
          double tol, const std::string& what) {
  require(actual.size() == expected.size(), what + ": size");
  for (std::size_t i = 0; i < actual.size(); ++i)
    if (!(std::abs(actual[i] - expected[i]) <= tol))
      throw std::runtime_error(what + ": s[" + std::to_string(i) + "] = " +
                               std::to_string(actual[i]) + ", expected " + std::to_string(expected[i]));
}

// Данные основного примера §15б.6.
const std::vector<double> example{.20, .20, .25, .60, .90, 1.00, 1.10, 1.35, 1.50, 1.40, 1.00, .60, .60};

double totalVariation(const std::vector<double>& u, const std::vector<double>& s) {
  double tv = 0;
  for (std::size_t i = 0; i < u.size(); ++i) tv += std::abs(s[i]);
  for (std::size_t i = 0; i + 1 < u.size(); ++i)
    tv += std::abs(u[i+1] - u[i] - 0.5 * (s[i] + s[i+1]));
  return tv;
}

// Определение 1 и утверждение 2 §15б для периодических данных.
void requireLimit(const std::vector<double>& u, const std::vector<double>& s, double tol) {
  const auto n = u.size();
  for (std::size_t i = 0; i < n; ++i) {
    const auto p = (i + n - 1) % n, q = (i + 1) % n;
    const double left = u[i] - u[p], right = u[q] - u[i];
    if (left * right <= 0) {
      require(s[i] == 0, "extremum cell must have zero increment");
      continue;
    }
    require(s[i] * right >= 0, "increment sign");
    const double roomLeft = 2 * std::abs(left) - std::abs(s[p]) - std::abs(s[i]);
    const double roomRight = 2 * std::abs(right) - std::abs(s[q]) - std::abs(s[i]);
    require(roomLeft >= -tol && roomRight >= -tol, "admissibility");
    require(std::min(roomLeft, roomRight) <= tol, "non-extremal cell must have a closed face");
  }
}

void lectureExample() {
  auto s = startSlopes(example, SlopeStart::Minmod, false);
  same(s, {0, 0, .05, .30, .10, .10, .10, .15, 0, -.10, -.40, 0, 0}, 1e-12, "minmod");
  require(std::abs(totalVariation(example, s) - 2.2) < 1e-12, "minmod TV");
  // Допустимый старт: предел за один проход.
  require(limitSlopes(example, s, SlopeLimit::Sequential, false) == 1, "one pass");
  same(s, {0, 0, .10, .50, .10, .10, .10, .30, 0, -.20, -.60, 0, 0}, 1e-12, "sequential limit");
  require(std::abs(totalVariation(example, s) - 2.2) < 1e-12, "limit TV");

  auto zero = cellSlopes(example, SlopeStart::Zero, SlopeLimit::Sequential, false);
  same(zero.values, {0, 0, .10, .60, 0, .20, 0, .30, 0, -.20, -.60, 0, 0}, 1e-12, "zero start");

  auto sim = cellSlopes(example, SlopeStart::Minmod, SlopeLimit::Simultaneous, false);
  same(sim.values, {0, 0, .10, .50, .10, .10, .10, .30, 0, -.188, -.612, 0, 0}, 1e-3, "simultaneous");
  require(sim.passes > 2, "simultaneous needs several iterations");
}

void nonUniqueness() {
  // §15б.8: средние 0, 1, 2, 3; пределы зависят от старта.
  const std::vector<double> u{0, 1, 2, 3};
  same(cellSlopes(u, SlopeStart::Zero, SlopeLimit::Sequential, false).values, {0, 2, 0, 0}, 1e-14, "(2;0)");
  same(cellSlopes(u, SlopeStart::Minmod, SlopeLimit::Sequential, false).values, {0, 1, 1, 0}, 1e-14, "(1;1)");
}

void randomData() {
  std::mt19937 random(15);
  std::uniform_real_distribution<double> value(-1, 1);
  for (int trial = 0; trial < 200; ++trial) {
    std::vector<double> u(12 + trial % 20);
    for (auto& x : u) x = value(random);
    for (auto start : {SlopeStart::Zero, SlopeStart::Minmod, SlopeStart::VanLeer, SlopeStart::ThirdOrder}) {
      // Утверждение 3: при любом старте не больше двух проходов с изменениями.
      const auto seq = cellSlopes(u, start, SlopeLimit::Sequential, true);
      require(seq.passes <= 2, "more than two sequential passes");
      requireLimit(u, seq.values, 1e-12);
    }
    const auto sim = cellSlopes(u, SlopeStart::Minmod, SlopeLimit::Simultaneous, true);
    requireLimit(u, sim.values, 1e-12);
  }
}

void transportStep() {
  // Один шаг (15б.3) по линейным данным: s = Δ, точный сдвиг прямой.
  const CartesianMesh<1> mesh({0}, {0.1}, {10});
  const TransportEquation1D model(1);
  State<1> state(mesh, {"u"}, 0);
  for (std::size_t i = 0; i < 10; ++i) state.component(0)[i] = i < 5 ? 0.0 : 1.0;
  TransportOperator1D op(mesh, model, 0.5, TransportScheme::Slopes, TVDLimiter::Minmod,
                         {SlopeStart::Minmod, SlopeLimit::Sequential});
  ExplicitSolver<1> solver(state, std::make_unique<TransportOperator1D>(op),
                           std::make_unique<ExplicitEuler<1>>(), std::numeric_limits<double>::max());
  RunOptions options;
  options.fixedStep = true;
  solver.run(1.0, {}, options);
  double tv = 0, mass = 0;
  const auto& u = solver.state().component(0);
  for (std::size_t i = 0; i < 10; ++i) {
    tv += std::abs(u[(i + 1) % 10] - u[i]);
    mass += u[i];
    require(u[i] >= -1e-14 && u[i] <= 1 + 1e-14, "new extremum in transport");
  }
  require(std::abs(mass - 5) < 1e-12, "transport mass");
  require(tv <= 2 + 1e-12, "transport TV growth");
}

void gasRun() {
  // Сод: обе версии semenov дают допустимое решение, с предиктором точнее, чем без него.
  const CartesianMesh<1> mesh({0}, {0.01}, {100});
  const RiemannProblem1D sod({1, 0, 1}, {0.125, 0, 0.1}, 0.5, 1.4);
  std::vector<double> error;
  for (bool predictor : {true, false}) {
    auto scheme = std::make_unique<SemenovScheme>(1.0, EulerReconstruction::Primitive,
        SlopeStart::Minmod, SlopeLimit::Sequential, predictor);
    auto op = std::make_unique<FiniteVolume>(mesh, 1.4, 0.4, ExactRiemannOptions{}, std::move(scheme));
    const auto& fv = *op;
    ExplicitSolver<1> solver(sod.initialState(mesh, 0), std::move(op),
                             std::make_unique<ExplicitEuler<1>>(), std::numeric_limits<double>::max());
    solver.run(0.2);
    require(fv.maxPasses() <= 2 && fv.reconstructions() == solver.acceptedSteps(), "gas passes");
    // Плато за контактным разрывом: p* = 0,30313.
    double deviation = 0;
    for (std::size_t i = 72; i < 82; ++i) {
      const auto w = EulerEquations(1.4).toPrimitive(eulerCell(solver.state(), i));
      deviation = std::max(deviation, std::abs(w.pressure - 0.30313));
    }
    error.push_back(deviation);
  }
  require(error[0] < 0.01, "semenov with predictor oscillates on Sod plateau");
  require(error[1] > error[0], "predictor must improve the Sod plateau");
}

void rejects() {
  bool failed = false;
  try {
    SemenovScheme(1.0, EulerReconstruction::Characteristic);
  } catch (const std::invalid_argument&) {
    failed = true;
  }
  require(failed, "characteristic variables must be rejected");
}
}  // namespace

int main() {
  try {
    lectureExample();
    nonUniqueness();
    randomData();
    transportStep();
    gasRun();
    rejects();
  } catch (const std::exception& e) {
    std::cerr << "limit-reconstruction-test: " << e.what() << '\n';
    return 1;
  }
  std::cout << "limit-reconstruction-test: ok\n";
}
