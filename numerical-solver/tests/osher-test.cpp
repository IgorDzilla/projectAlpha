#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"
#include "numerics/methods/riemann/OsherRiemannSolver.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void near(double actual, double expected, double tolerance, const char* message) {
  if (!std::isfinite(actual) || std::abs(actual - expected) > tolerance) {
    std::cerr << message << ": expected " << expected << ", got " << actual << '\n';
    throw std::runtime_error(message);
  }
}

void checkFlux(const EulerFlux& actual, const EulerFlux& expected,
               double tolerance, const char* message) {
  near(actual.mass, expected.mass, tolerance, message);
  near(actual.momentum, expected.momentum, tolerance, message);
  near(actual.energy, expected.energy, tolerance, message);
}

void checkMissingPath(const OsherRiemannSolver& solver, const EulerPrimitiveState& left,
                      const EulerPrimitiveState& right) {
  try {
    solver.flux(left, right);
  } catch (const std::domain_error&) {
    return;
  }
  throw std::runtime_error("Osher accepted a path without positive intermediate pressure");
}
}

int main() {
  try {
    constexpr double gamma = 1.4;
    const EulerEquations gas(gamma);
    const OsherRiemannSolver physical(gamma);
    const OsherRiemannSolver original(gamma, OsherOrdering::O);

    const EulerPrimitiveState sodLeft{1.0, 0.0, 1.0};
    const EulerPrimitiveState sodRight{0.125, 0.0, 0.1};
    checkFlux(physical.flux(sodLeft, sodRight), {0.3951, 0.6699, 1.1535}, 6e-5,
              "Sod flux, P ordering (lecture)");
    // Для Сода смена порядка меняет знак uStar. В O получаем
    // F_L + F_R - F(starLeft), поэтому меняется компонент импульса.
    checkFlux(original.flux(sodLeft, sodRight), {0.3951, 0.4301, 1.1535}, 6e-5,
              "Sod flux, O ordering");
    checkMissingPath(physical, {1.0, -10.0, 0.4}, {1.0, 10.0, 0.4});
    checkMissingPath(original, {1.0, 10.0, 0.4}, {1.0, -10.0, 0.4});

    const EulerPrimitiveState expansionLeft{1.0, 0.9, 1.0};
    const double expansionDensity = 0.5;
    EulerPrimitiveState expansionRight{expansionDensity, 0.0,
                                      std::pow(expansionDensity, gamma)};
    expansionRight.velocity = expansionLeft.velocity
        + 2.0 * (gas.soundSpeed(expansionLeft) - gas.soundSpeed(expansionRight)) / (gamma - 1.0);
    const ExactEulerRiemannSolver exact(gamma);
    const auto fan = exact.solve(expansionLeft, expansionRight);
    const auto sonic = exact.sample(fan, 0.0);
    near(sonic.velocity, gas.soundSpeed(sonic), 1e-7, "Reference sonic state is inside the fan");
    const auto fanFlux = gas.physicalFlux(sonic);

    for (const auto* solver : {&physical, &original}) {
      const EulerPrimitiveState uniform{1.3, -0.5, 0.8};
      checkFlux(solver->flux(uniform, uniform), gas.physicalFlux(uniform), 1e-12,
                "Consistency with the physical flux");
      checkFlux(solver->flux({1.4, 0.0, 1.0}, {1.0, 0.0, 1.0}),
                {0.0, 1.0, 0.0}, 1e-12, "Stationary contact");
      const EulerPrimitiveState contactRight{1.0, -0.2, 1.0};
      checkFlux(solver->flux({1.4, -0.2, 1.0}, contactRight),
                gas.physicalFlux(contactRight), 1e-12, "Moving contact");
      checkFlux(solver->flux(expansionLeft, expansionRight), fanFlux, 1e-7,
                "Sonic split on the first acoustic family");
      checkFlux(solver->flux({expansionRight.density, -expansionRight.velocity,
                             expansionRight.pressure},
                            {expansionLeft.density, -expansionLeft.velocity,
                             expansionLeft.pressure}),
                {-fanFlux.mass, fanFlux.momentum, -fanFlux.energy}, 1e-7,
                "Sonic split on the third acoustic family");
    }
    const auto toro2 = physical.flux({1.0, -2.0, 0.4}, {1.0, 2.0, 0.4});
    near(toro2.mass, 0.0, 1e-12, "Toro 2 symmetry of the mass flux");
    near(toro2.energy, 0.0, 1e-12, "Toro 2 symmetry of the energy flux");

    std::cout << "Osher flux tests passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
