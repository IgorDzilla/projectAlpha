#include "numerics/methods/riemann/RoeRiemannSolver.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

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

void checkInvalidState(const RoeRiemannSolver& roe, const EulerPrimitiveState& left,
                       const EulerPrimitiveState& right, const char* side) {
  try {
    roe.flux(left, right);
  } catch (const std::invalid_argument& error) {
    const std::string prefix = std::string("Roe ") + side + " state:";
    if (std::string(error.what()).compare(0, prefix.size(), prefix) != 0)
      throw std::runtime_error("Roe error must identify the invalid input side");
    return;
  }
  throw std::runtime_error("Roe accepted an invalid state");
}
}

int main() {
  try {
    constexpr double gamma = 1.4;
    const EulerEquations gas(gamma);
    const RoeRiemannSolver roe(gamma);
    const RoeRiemannSolver rawRoe(gamma, false);

    const EulerPrimitiveState uniform{1.3, -0.5, 0.8};
    checkInvalidState(roe, {0.0, 0.0, 1.0}, uniform, "left");
    checkInvalidState(roe, uniform, {1.0, 0.0, -1.0}, "right");
    checkInvalidState(roe, uniform,
                      {1.0, std::numeric_limits<double>::quiet_NaN(), 1.0}, "right");
    const RiemannFlux& face = roe;
    const auto result = face(uniform, uniform);
    near(result.signalSpeed, std::abs(uniform.velocity) + gas.soundSpeed(uniform),
         1e-12, "Uniform signal speed");
    checkFlux(result.flux, gas.physicalFlux(uniform), 1e-12,
              "Consistency with the physical flux");

    // Числа приведены в §17.7 с четырьмя знаками после запятой.
    checkFlux(roe.flux({1.0, 0.0, 1.0}, {0.125, 0.0, 0.1}),
              {0.3907, 0.5500, 1.2959}, 6e-5, "Sod flux from the lecture");

    checkFlux(roe.flux({1.4, 0.0, 1.0}, {1.0, 0.0, 1.0}),
              {0.0, 1.0, 0.0}, 1e-12, "Stationary contact");
    const EulerPrimitiveState fastLeft{1.0, 4.0, 1.0};
    const EulerPrimitiveState fastRight{0.8, 4.2, 0.7};
    checkFlux(roe.flux(fastLeft, fastRight), gas.physicalFlux(fastLeft), 1e-11,
              "Supersonic flow to the right");
    const EulerPrimitiveState reverseLeft{1.0, -4.0, 1.0};
    const EulerPrimitiveState reverseRight{0.8, -4.2, 0.7};
    checkFlux(roe.flux(reverseLeft, reverseRight), gas.physicalFlux(reverseRight), 1e-11,
              "Supersonic flow to the left");

    const EulerPrimitiveState expansionLeft{1.0, 0.9, 1.0};
    EulerPrimitiveState expansionRight{0.5, 0.0, std::pow(0.5, gamma)};
    // Изоэнтропическое разрежение с u-a < 0 слева и u-a > 0 справа.
    expansionRight.velocity = expansionLeft.velocity +
        2.0 * (gas.soundSpeed(expansionLeft) - gas.soundSpeed(expansionRight)) / (gamma - 1.0);
    const auto fixed = roe.flux(expansionLeft, expansionRight);
    const auto raw = rawRoe.flux(expansionLeft, expansionRight);
    if (fixed.mass <= raw.mass + 1e-5)
      throw std::runtime_error("Entropy fix must affect the transonic rarefaction");

    // На начальном разрыве Торо-2 поток конечен. Проверка относится к одной
    // грани и не предполагает положительности решения на следующих шагах.
    const auto expansion = roe.flux({1.0, -2.0, 0.4}, {1.0, 2.0, 0.4});
    near(expansion.mass, 0.0, 1e-12, "Toro 2 symmetry of the mass flux");
    near(expansion.energy, 0.0, 1e-12, "Toro 2 symmetry of the energy flux");

    std::cout << "Roe flux tests passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
