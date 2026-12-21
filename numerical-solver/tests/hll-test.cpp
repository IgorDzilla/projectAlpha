#include "numerics/methods/riemann/HllRiemannSolver.hpp"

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
}

int main() {
  try {
    constexpr double gamma = 1.4;
    const EulerEquations gas(gamma);
    const HllRiemannSolver hll;
    const EulerPrimitiveState sodLeft{1.0, 0.0, 1.0};
    const EulerPrimitiveState sodRight{0.125, 0.0, 0.1};

    const auto sodSpeeds = hll.waveSpeeds(sodLeft, sodRight);
    near(sodSpeeds.left, -1.1832, 6e-5, "Sod left speed from section 19.4");
    near(sodSpeeds.right, 1.1519, 6e-5, "Sod right speed from section 19.4");
    checkFlux(hll.flux(sodLeft, sodRight), {0.5107, 0.5440, 1.3133},
              6e-5, "Sod HLL flux from section 19.4");

    const HllRiemannSolver davis(gamma, HllSpeedEstimate::Davis);
    const auto davisSpeeds = davis.waveSpeeds(sodLeft, sodRight);
    near(davisSpeeds.right, std::sqrt(gamma), 1e-12, "Davis takes the largest data speed");

    const HllRiemannSolver toro(gamma, HllSpeedEstimate::Toro);
    const auto toroSpeeds = toro.waveSpeeds(sodLeft, sodRight);
    near(toroSpeeds.left, -std::sqrt(gamma), 1e-12, "Toro rarefaction speed");
    if (toroSpeeds.right <= gas.soundSpeed(sodRight))
      throw std::runtime_error("Toro pressure estimate must increase the right shock speed");

    for (auto estimate : {HllSpeedEstimate::Davis, HllSpeedEstimate::Einfeldt,
                          HllSpeedEstimate::Toro}) {
      const HllRiemannSolver solver(gamma, estimate);
      const EulerPrimitiveState uniform{1.2, 0.3, 0.9};
      checkFlux(solver.flux(uniform, uniform), gas.physicalFlux(uniform),
                1e-12, "Consistency with the physical flux");

      const EulerPrimitiveState fastLeft{1.0, 4.0, 1.0};
      const EulerPrimitiveState fastRight{0.8, 4.2, 0.7};
      checkFlux(solver.flux(fastLeft, fastRight), gas.physicalFlux(fastLeft),
                1e-12, "Both waves travel to the right");
      const EulerPrimitiveState reverseLeft{1.0, -4.0, 1.0};
      const EulerPrimitiveState reverseRight{0.8, -4.2, 0.7};
      checkFlux(solver.flux(reverseLeft, reverseRight), gas.physicalFlux(reverseRight),
                1e-12, "Both waves travel to the left");
    }

    // В Торо-2 проверяем допустимость промежуточного состояния из
    // соотношения F_HLL = F_L + S_L * (Q_star - Q_L).
    const EulerPrimitiveState expansionLeft{1.0, -2.0, 0.4};
    const EulerPrimitiveState expansionRight{1.0, 2.0, 0.4};
    const auto leftState = gas.toConservative(expansionLeft);
    const auto leftFlux = gas.physicalFlux(expansionLeft);
    const auto speeds = hll.waveSpeeds(expansionLeft, expansionRight);
    const auto expansionFlux = hll.flux(expansionLeft, expansionRight);
    const auto star = gas.toPrimitive({
        leftState.density + (expansionFlux.mass - leftFlux.mass) / speeds.left,
        leftState.momentum + (expansionFlux.momentum - leftFlux.momentum) / speeds.left,
        leftState.energy + (expansionFlux.energy - leftFlux.energy) / speeds.left});
    near(star.velocity, 0.0, 1e-12, "Toro 2 symmetry in the HLL intermediate state");

    try {
      hll.flux({1.0, 0.0, -0.1}, sodRight);
      throw std::runtime_error("HLL accepted a negative pressure");
    } catch (const std::invalid_argument&) {
    }

    std::cout << "HLL flux tests passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
