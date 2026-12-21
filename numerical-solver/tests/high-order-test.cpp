#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "numerics/diagnostics/DensityMetrics.hpp"
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/integrators/SspRungeKutta3.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/methods/HopfOperator.hpp"
#include "numerics/methods/MacCormack.hpp"
#include "numerics/methods/TransportOperator.hpp"
#include "numerics/methods/riemann/HllcRiemannSolver.hpp"
#include "numerics/methods/schemes/HighOrderScheme.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/problems/TransportProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

namespace {
constexpr double pi = 3.14159265358979323846;

void require(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

void near(double a, double b, double tol, const std::string& what) {
  if (!(std::abs(a - b) <= tol))
    throw std::runtime_error(what + ": " + std::to_string(a) + " vs " + std::to_string(b));
}

// На квадратичном профиле все шаблоны ENO точны, поэтому точны и ENO-3, и WENO-5.
void reconstructionExactOnParabola() {
  const auto average = [](double a) { return (std::pow(a + 1, 3) - std::pow(a, 3)) / 3; };
  std::array<double, 5> v{};
  for (int k = 0; k < 5; ++k) v[k] = 2 + 0.5 * average(k - 2) - 0.3 * (k - 1.5);
  const double edge = 2 + 0.5 * 1 - 0.3 * 1;  // точное значение при x = 1 (правая грань v[2])
  int stencil = -1;
  near(reconstruction::eno3Edge(v, &stencil), edge, 1e-13, "ENO-3 parabola");
  require(stencil >= 0 && stencil <= 2, "ENO-3 stencil index");
  near(reconstruction::weno5Edge(v), edge, 1e-13, "WENO-5 parabola");
  // У скачка ENO выбирает гладкий шаблон слева, а WENO почти не даёт выброса.
  const std::array<double, 5> step{1, 1, 1, 0, 0};
  near(reconstruction::eno3Edge(step, &stencil), 1, 1e-14, "ENO-3 step");
  require(stencil == 0, "ENO-3 must take the left stencil at a step");
  const double w = reconstruction::weno5Edge(step);
  require(w <= 1 + 1e-12 && w >= 0.99, "WENO-5 overshoot at a step");
}

void hllcConsistency() {
  const HllcRiemannSolver hllc(1.4);
  const EulerEquations gas(1.4);
  for (const EulerPrimitiveState w : {EulerPrimitiveState{1, 0.3, 1}, {0.2, -1.5, 0.05}, {5, 19, 460}}) {
    const auto f = hllc(w, w).flux, exact = gas.physicalFlux(w);
    near(f.mass, exact.mass, 1e-12, "HLLC mass consistency");
    near(f.momentum, exact.momentum, 1e-12 * std::abs(exact.momentum), "HLLC momentum consistency");
    near(f.energy, exact.energy, 1e-12 * std::abs(exact.energy), "HLLC energy consistency");
  }
  // Неподвижный контактный разрыв: поток (0, p, 0) без размазывания.
  const auto contact = hllc({1, 0, 0.7}, {0.1, 0, 0.7}).flux;
  near(contact.mass, 0, 1e-14, "HLLC contact mass");
  near(contact.momentum, 0.7, 1e-14, "HLLC contact momentum");
  near(contact.energy, 0, 1e-14, "HLLC contact energy");
}

State<1> entropyWave(const CartesianMesh<1>& mesh) {
  State<1> state(mesh, {"density", "momentum", "energy"}, 0);
  const auto n = mesh.cellCount();
  const double h = pi / n, amplitude = 0.2 * std::sin(h) / h;
  for (std::size_t i = 0; i < n; ++i) {
    const double rho = 1 + amplitude * std::sin(2 * pi * (i + 0.5) / n);
    state.component(0)[i] = rho;
    state.component(1)[i] = rho;
    state.component(2)[i] = 1 / 0.4 + 0.5 * rho;
  }
  return state;
}

double entropyError(HighOrderKind kind, std::size_t n, double cfl) {
  CartesianMesh<1> mesh({0}, {1.0 / n}, {n});
  const auto initial = entropyWave(mesh);
  ExplicitSolver<1> solver(initial,
      std::make_unique<FiniteVolume>(mesh, std::make_unique<HllcRiemannSolver>(1.4), cfl,
          std::make_unique<HighOrderScheme>(kind), EulerBoundary::Periodic),
      std::make_unique<SspRungeKutta3<1>>(), 1e9);
  solver.run(1.0);
  double error = 0;
  for (std::size_t i = 0; i < n; ++i)
    error += std::abs(solver.state().component(0)[i] - initial.component(0)[i]) / n;
  return error;
}

// Энтропийная волна за период: ENO-3 с SSP РК-3 даёт третий порядок, WENO-5 при dt ~ dx^(5/3) — пятый.
void smoothOrders() {
  const double e1 = entropyError(HighOrderKind::Eno3, 20, 0.4), e2 = entropyError(HighOrderKind::Eno3, 40, 0.4);
  require(std::log2(e1 / e2) > 2.7, "ENO-3 smooth order " + std::to_string(std::log2(e1 / e2)));
  const auto weno = [](std::size_t n) {
    return entropyError(HighOrderKind::Weno5, n, 0.4 * std::pow(1.0 / n, 2.0 / 3));
  };
  const double w1 = weno(20), w2 = weno(40);
  require(std::log2(w1 / w2) > 4.5, "WENO-5 smooth order " + std::to_string(std::log2(w1 / w2)));
}

// Для линейного потока схема Мак-Кормака совпадает с Лаксом — Вендроффом (23.13).
void linearMacCormackIsLaxWendroff() {
  CartesianMesh<1> mesh({0}, {1.0 / 50}, {50});
  const auto initial = TransportProblem1D::composite().initialState(mesh);
  const TransportEquation1D model(1.0);
  for (bool alternate : {false, true}) {
    TransportOperator1D mac(mesh, model, 0.8, TransportScheme::MacCormack, TVDLimiter::Minmod, {}, alternate);
    TransportOperator1D lw(mesh, model, 0.8, TransportScheme::LaxWendroff);
    const double dt = mac.maxExplicitEulerStep(initial);
    for (int step = 0; step < 2; ++step) {
      auto a = initial.makeFields(), b = initial.makeFields();
      mac.evaluateForStep(initial, dt, a);
      lw.evaluateForStep(initial, dt, b);
      mac.onStepAccepted(step + 1);
      for (std::size_t i = 0; i < 50; ++i) near(a[0][i], b[0][i], 1e-11, "MacCormack vs Lax-Wendroff");
    }
  }
}

// §23.11: f(-1) = f(1), поэтому скачок -1|1 уравнения Хопфа остаётся неподвижным.
void macCormackRetry() {
  CartesianMesh<1> mesh({0}, {.25}, {4});
  State<1> state(mesh, {"u"});
  for (int i=0; i<4; ++i) state.component(0)[i] = i+1;
  HopfOperator1D op(mesh, 0.8, HopfScheme::MacCormack, true);
  auto first = state.makeFields(), retry = first, reverse = first;
  op.evaluateForStep(state, .01, first);
  op.evaluateForStep(state, .01, retry);
  op.onStepAccepted(1);
  op.evaluateForStep(state, .01, reverse);
  near(first[0][0], retry[0][0], 1e-14, "retry changed predictor direction");
  require(std::abs(first[0][0]-reverse[0][0])>1e-5, "accepted step did not reverse direction");
}

void hopfStationaryJump() {
  CartesianMesh<1> mesh({0}, {1.0 / 40}, {40});
  State<1> state(mesh, {"u"}, 0);
  for (std::size_t i = 0; i < 40; ++i) state.component(0)[i] = i < 20 ? -1 : 1;
  HopfOperator1D op(mesh, 0.8, HopfScheme::MacCormack);
  auto rates = state.makeFields();
  op.evaluateForStep(state, op.maxExplicitEulerStep(state), rates);
  for (std::size_t i = 0; i < 40; ++i) near(rates[0][i], 0, 1e-14, "Hopf jump must stay");
}

std::array<double, 3> totals(const State<1>& s) {
  std::array<double, 3> sum{};
  for (std::size_t c = 0; c < 3; ++c)
    for (std::size_t i = 0; i < s.mesh().cellCount(); ++i) sum[c] += s.component(c)[i];
  return sum;
}

// Консервативная форма (23.16) и вязкость в виде разности потоков сохраняют суммы на периодической сетке.
void macCormackConservation() {
  CartesianMesh<1> mesh({0}, {1.0 / 64}, {64});
  const auto initial = RiemannProblem1D({1, 0.4, 1}, {0.6, -0.1, 0.5}, 0.5).initialState(mesh);
  const auto before = totals(initial);
  for (bool alternate : {false, true}) {
    ExplicitSolver<1> solver(initial,
        std::make_unique<MacCormackEuler>(mesh, 1.4, 0.8, 1.0, alternate, EulerBoundary::Periodic),
        std::make_unique<ExplicitEuler<1>>(), 1e9);
    solver.run(0.1, [&](const State<1>& layer) {
      const auto now = totals(layer);
      for (std::size_t c = 0; c < 3; ++c) near(now[c], before[c], 1e-11, "MacCormack conservation");
    });
    require(solver.acceptedSteps() > 5, "MacCormack test must take several steps");
  }
}

double sodError(double kappa, std::size_t n) {
  CartesianMesh<1> mesh({0}, {1.0 / n}, {n});
  const EulerPrimitiveState left{1, 0, 1}, right{0.125, 0, 0.1};
  ExplicitSolver<1> solver(RiemannProblem1D(left, right, 0.5).initialState(mesh),
      std::make_unique<MacCormackEuler>(mesh, 1.4, 0.8, kappa), std::make_unique<ExplicitEuler<1>>(), 1e9);
  solver.run(0.2);
  const auto reference = riemannDensityAverages(mesh, ExactEulerRiemannSolver(1.4), left, right, 0.5, 0.2);
  double error = 0;
  for (std::size_t i = 0; i < n; ++i) error += std::abs(solver.state().component(0)[i] - reference[i]) / n;
  return error;
}

// §23.16: без вязкости схема сходится к неверному решению, с вязкостью ошибка убывает.
void macCormackViscosity() {
  const double k0 = sodError(0, 200), k1 = sodError(1, 200);
  require(k0 > 0.02, "kappa = 0 must keep the rarefaction shock");
  require(k1 < 0.0065, "kappa = 1 Sod error " + std::to_string(k1));
  require(sodError(1, 100) > 1.4 * k1, "kappa = 1 must converge");
}
}  // namespace

int main() {
  try {
    reconstructionExactOnParabola();
    hllcConsistency();
    smoothOrders();
    linearMacCormackIsLaxWendroff();
    hopfStationaryJump();
    macCormackRetry();
    macCormackConservation();
    macCormackViscosity();
    std::cout << "High-order and MacCormack checks passed\n";
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
