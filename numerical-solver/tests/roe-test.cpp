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

// Скачок уплотнения с M=2 в системе фронта, gamma=1.4.
// Соотношения Ранкина–Гюгонио дают rho_R/rho_L=8/3 и p_R/p_L=9/2.
void isolatedShock(const RoeRiemannSolver& roe) {
  const EulerEquations gas(1.4);
  const double u = 2 * std::sqrt(1.4);
  for (double speed : {-0.3, 0.0, 0.3}) {
    const EulerPrimitiveState left{1, u + speed, 1};
    const EulerPrimitiveState right{8.0/3, 3*u/8 + speed, 4.5};
    const auto expected = gas.physicalFlux(speed < 0 ? right : left);
    checkFlux(roe.flux(left, right), expected, 2e-12, "Isolated shock");
  }
}

void movingContact() {
  constexpr double gamma = 5.0/3;
  const EulerEquations gas(gamma);
  for (bool fix : {false, true}) {
    const RoeRiemannSolver roe(gamma, fix);
    for (double speed : {-0.25, 0.25}) {
      const EulerPrimitiveState left{2.0, speed, 1.5}, right{0.25, speed, 1.5};
      const auto face = roe(left, right);
      checkFlux(face.flux, gas.physicalFlux(speed < 0 ? right : left), 1e-12,
                "Moving contact at non-default gamma");
      near(face.signalSpeed, std::abs(speed) + gas.soundSpeed(right), 1e-12,
           "Fastest signal at a contact");
    }
    if (roe.riemannSolves() != 2 || roe.physicalFluxEvaluations() != 4)
      throw std::runtime_error("Wrong Roe operation counts");
  }
}

// При отражении меняются знаки потоков массы и энергии. Поправка должна
// одинаково обрабатывать оба акустических семейства.
void reflectedFan(const RoeRiemannSolver& roe, EulerPrimitiveState left,
                  EulerPrimitiveState right) {
  const auto original = roe(left, right);
  left.velocity *= -1;
  right.velocity *= -1;
  const auto reflected = roe(right, left);
  const auto& f = original.flux;
  checkFlux(reflected.flux, {-f.mass, f.momentum, -f.energy}, 1e-12, "Reflected fan");
  near(reflected.signalSpeed, original.signalSpeed, 1e-12, "Reflected signal speed");
}

// Пробный шаг Годунова на Торо-2 в ячейке слева от разрыва. Поток на
// внешней грани физический, на общей — Роу. Состояние ещё не принято.
void toro2TrialStep(const RoeRiemannSolver& roe) {
  const EulerEquations gas(1.4);
  const EulerPrimitiveState left{1, -2, 0.4}, right{1, 2, 0.4};
  const auto face = roe.flux(left, right);
  near(face.mass, 0, 1e-12, "Toro 2 symmetry of the mass flux");
  near(face.energy, 0, 1e-12, "Toro 2 symmetry of the energy flux");
  const auto outer = gas.physicalFlux(left);
  const double dtOverDx = 0.9 / (std::abs(left.velocity) + gas.soundSpeed(left));
  auto trial = gas.toConservative(left);
  trial.density += dtOverDx * (outer.mass - face.mass);
  trial.momentum += dtOverDx * (outer.momentum - face.momentum);
  trial.energy += dtOverDx * (outer.energy - face.energy);
  const double pressure = (gas.gamma()-1) *
      (trial.energy - 0.5*trial.momentum*trial.momentum/trial.density);
  near(trial.density, 0.34505717, 5e-9, "Toro 2 trial density");
  near(pressure, -0.29851997, 5e-9, "Toro 2 trial pressure");
}
}

int main() {
  try {
    constexpr double gamma = 1.4;
    const EulerEquations gas(gamma);
    const RoeRiemannSolver roe(gamma);
    const RoeRiemannSolver rawRoe(gamma, false);
    isolatedShock(roe);
    isolatedShock(rawRoe);
    movingContact();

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
    reflectedFan(roe, expansionLeft, expansionRight);
    reflectedFan(rawRoe, expansionLeft, expansionRight);
    checkFlux(raw, gas.physicalFlux(expansionLeft), 1e-12, "Uncorrected expansion");
    // В звуковой точке веера u=a. Инвариант u+2a/(gamma-1) и p/rho^gamma=1
    // дают независимый эталон для массового потока.
    const double sonic = ((gamma-1)*expansionLeft.velocity + 2*gas.soundSpeed(expansionLeft))
                         / (gamma+1);
    const double exactMass = sonic * std::pow(sonic*sonic/gamma, 1/(gamma-1));
    if (!(std::abs(fixed.mass - exactMass) < std::abs(raw.mass - exactMass)))
      throw std::runtime_error("Entropy fix did not reduce mass flux error in this fan");

    toro2TrialStep(roe);

    std::cout << "Roe flux tests passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
