#include <iostream>

#include "numerics/integrators/CavityStepper.hpp"
#include "numerics/methods/MacCormackStages.hpp"

namespace {
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

void near(double value, double expected, double tolerance, const char* message) {
  require(std::abs(value - expected) <= tolerance, message);
}

void example() {
  // Числовой пример §23.4 для уравнения неразрывности.
  double star = maccormack::update(1, 1, .1, .26 - .20, .08 - .10, 0, false);
  near(star, .996, 1e-14, "predictor");
  near(maccormack::update(1, star, .1, .21 - .18, .12 - .11, 0, true), .996, 1e-14, "corrector");

  // Шаги по x и y различны. u_xx=2, u_yy=4, v_xy=3.
  std::vector<double> u(35), v(35);
  for (int j = 0; j < 5; ++j)
    for (int i = 0; i < 7; ++i) {
      double x = i / 6., y = j / 4.;
      u[7 * j + i] = x * x + 2 * y * y;
      v[7 * j + i] = 3 * x * y;
    }
  near(maccormack::viscous(u, v, 17, 7, 6, 4, 4. / 3, 1), 4. * 2 / 3 + 4 + 1, 1e-13,
       "mixed derivative");
  near(maccormack::viscous(v, u, 17, 7, 6, 4, 1, 4. / 3), 0, 1e-13, "linear derivatives");
}

void rest() {
  CavityOptions o{11, 8};
  o.lidVelocity = 0;
  o.initialDensity = 2;
  CavityStepper solver(o);
  near(solver.soundSpeed(), 20, 0, "sound speed");
  near(solver.viscosity(), .02, 1e-15, "dynamic viscosity");
  double k = std::hypot(10., 7.);
  near(solver.timeStep(), .4 / (20 * k + .02 * k * k), 1e-15, "viscous CFL");
  while (solver.state().time() < .02) solver.advance(.02);
  auto m = solver.metrics();
  near(m.mass, 2, 1e-13, "mass at rest");
  near(m.speed, 0, 0, "velocity at rest");
  near(m.kinetic, 0, 0, "energy at rest");
  near(solver.state().time(), .02, 0, "short final step");
  const auto steps = solver.steps();
  try {
    solver.advance(.02);
    require(false, "non advancing step");
  } catch (const std::invalid_argument&) {
  }
  require(steps == solver.steps() && solver.state().time() == .02, "failed step changed state");
}

void directions() {
  CavityOptions o{11, 9};
  CavityStepper alternating(o);
  o.alternate = false;
  CavityStepper fixed(o);
  alternating.advance(1);
  fixed.advance(1);
  for (int step = 0; step < 2; ++step) {
    double difference = 0;
    for (std::size_t k = 0; k < o.nx * o.ny; ++k)
      difference += std::abs(alternating.state().component(0)[k] - fixed.state().component(0)[k]);
    if (step == 0) near(difference, 0, 0, "first predictor must be forward");
    else require(difference > 1e-8, "second predictor must change direction");
    alternating.advance(1);
    fixed.advance(1);
  }
}

void cavity() {
  CavityOptions o{17, 17};
  CavityStepper solver(o);
  const auto& s = solver.state();
  require(s.location() == FieldLocation::Node && s.component(0).size() == 289, "node layout");
  const auto dt = solver.advance(1);
  // Первый шаг передаёт импульс от крышки через вязкость на один внутренний ряд.
  const auto top = 16 * 17 + 8;
  const double a = dt * .01 * 16 * 16;
  near(s.component(1)[top - 17], a * (1 - a), 1e-13, "viscous transfer");
  near(s.component(1)[top - 34], .5 * a * a, 1e-13, "corrector uses predicted velocities");
  while (s.time() < 4) solver.advance(4);
  const auto& r = s.component(0);
  for (std::size_t k = 0; k < r.size(); ++k) {
    auto i = k % 17, j = k / 17;
    if (i == 0 || i == 16 || j == 0 || j == 16) {
      near(s.component(1)[k] / r[k], j == 16 && i != 0 && i != 16 ? 1 : 0, 1e-14, "no slip");
      near(s.component(2)[k], 0, 0, "wall normal velocity");
    }
  }
  auto m = solver.metrics();
  near(m.mass, 1, .001, "mass drift");
  require(m.minDensity > .98 && m.maxDensity < 1.02, "density range");
  require(s.component(1)[8 * 17 + 8] < -.05 && s.component(2)[8 * 17 + 14] < -.05,
          "clockwise circulation");
}
}  // namespace

int main() {
  try {
    example();
    rest();
    directions();
    cavity();
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
