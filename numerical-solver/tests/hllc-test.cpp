#include "numerics/methods/riemann/HllcRiemannSolver.hpp"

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
    const HllcRiemannSolver hllc;
    const EulerPrimitiveState sodLeft{1.0, 0.0, 1.0};
    const EulerPrimitiveState sodRight{0.125, 0.0, 0.1};

    checkFlux(hllc(sodLeft, sodRight).flux, {0.4311, 0.4900, 1.1629},
              8e-5, "Sod HLLC flux from section 20.5");
    checkFlux(hllc(sodRight, sodLeft).flux, {-0.4311, 0.4900, -1.1629},
              8e-5, "Mirrored Sod selects the right star state");

    const EulerPrimitiveState uniform{1.3, -0.5, 0.8};
    checkFlux(hllc(uniform, uniform).flux, gas.physicalFlux(uniform),
              1e-12, "Consistency with the physical flux");
    checkFlux(hllc({1.4, 0.0, 1.0}, {1.0, 0.0, 1.0}).flux,
              {0.0, 1.0, 0.0}, 1e-12, "Exact stationary contact");
    const EulerPrimitiveState contactRight{1.0, -0.2, 1.0};
    checkFlux(hllc({1.4, -0.2, 1.0}, contactRight).flux,
              gas.physicalFlux(contactRight), 1e-12, "Exact moving contact");

    const EulerPrimitiveState fastLeft{1.0, 4.0, 1.0};
    const EulerPrimitiveState fastRight{0.8, 4.2, 0.7};
    checkFlux(hllc(fastLeft, fastRight).flux, gas.physicalFlux(fastLeft),
              1e-12, "Both outer waves travel to the right");
    const EulerPrimitiveState reverseLeft{1.0, -4.0, 1.0};
    const EulerPrimitiveState reverseRight{0.8, -4.2, 0.7};
    checkFlux(hllc(reverseLeft, reverseRight).flux, gas.physicalFlux(reverseRight),
              1e-12, "Both outer waves travel to the left");

    // На начальной грани Торо-2 S_* = 0. Проверяем симметрию потока.
    const auto expansionFlux = hllc({1.0, -2.0, 0.4}, {1.0, 2.0, 0.4}).flux;
    near(expansionFlux.mass, 0.0, 1e-12, "Toro 2 symmetry of the mass flux");
    near(expansionFlux.energy, 0.0, 1e-12, "Toro 2 symmetry of the energy flux");

    try {
      hllc({0.0, 0.0, 0.4}, sodRight);
      throw std::runtime_error("HLLC accepted zero density");
    } catch (const std::invalid_argument&) {
    }

    std::cout << "HLLC flux tests passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
