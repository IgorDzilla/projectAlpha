#include "numerics/methods/riemann/RoeRiemannSolver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace {
struct RoeSideData {
  EulerFlux flux;
  double soundSpeed;
};

RoeSideData evaluateSide(const EulerEquations& gas, const EulerPrimitiveState& state,
                         const char* side) {
  try {
    return {gas.physicalFlux(state), gas.soundSpeed(state)};
  } catch (const std::invalid_argument& error) {
    throw std::invalid_argument(std::string("Roe ") + side + " state: " + error.what());
  } catch (const std::runtime_error& error) {
    throw std::runtime_error(std::string("Roe ") + side + " state: " + error.what());
  }
}

// Формулы (17.13)–(17.14). На сжимающейся волне модуль скорости сохраняется.
double entropyFixedSpeed(double roeSpeed, double leftSpeed, double rightSpeed) {
  const double magnitude = std::abs(roeSpeed);
  if (rightSpeed <= leftSpeed)
    return magnitude;

  const double delta = std::max({0.0, roeSpeed - leftSpeed, rightSpeed - roeSpeed});
  if (magnitude >= delta)
    return magnitude;

  const double ratio = magnitude / delta;
  return 0.5 * delta * (1.0 + ratio * ratio);
}
}

RoeRiemannSolver::RoeRiemannSolver(double gamma, bool entropyFix)
    : RiemannFlux(gamma), entropyFix_(entropyFix) {}

// CHECK: RIEMANN_ROE
FaceFluxResult RoeRiemannSolver::operator()(const EulerPrimitiveState& left,
                                             const EulerPrimitiveState& right) const {
  ++solves_;
  const auto [leftFlux, leftSound] = evaluateSide(gas_, left, "left");
  const auto [rightFlux, rightSound] = evaluateSide(gas_, right, "right");
  const double gammaMinusOne = gas_.gamma() - 1.0;

  // Средние Роу (17.8). Веса пропорциональны sqrt(rho).
  const double leftRoot = std::sqrt(left.density);
  const double rightRoot = std::sqrt(right.density);
  const double rootSum = leftRoot + rightRoot;
  const double leftWeight = leftRoot / rootSum;
  const double rightWeight = rightRoot / rootSum;
  const double velocity = leftWeight * left.velocity + rightWeight * right.velocity;
  const double velocityJump = right.velocity - left.velocity;
  const double thermalSoundSquared = (leftWeight * leftSound) * leftSound
                                    + (rightWeight * rightSound) * rightSound;
  const double weightedVelocityJump = std::sqrt(leftWeight * rightWeight) * velocityJump;
  // Это (gamma - 1) * (H_roe - u_roe^2 / 2), раскрытое без вычитания
  // почти одинаковых энергий при большой скорости газа.
  const double soundSquared = thermalSoundSquared
      + (0.5 * gammaMinusOne * weightedVelocityJump) * weightedVelocityJump;
  if (!std::isfinite(soundSquared) || soundSquared <= 0.0)
    throw std::runtime_error("Invalid Roe sound speed");

  const double sound = std::sqrt(soundSquared);
  const double kineticEnergy = 0.5 * velocity * velocity;
  const double enthalpy = soundSquared / gammaMinusOne + kineticEnergy;
  if (!std::isfinite(enthalpy))
    throw std::runtime_error("Non-finite Roe enthalpy");

  // Разложение скачка Q_R - Q_L по трём собственным векторам, (17.9)–(17.10).
  const double pressureJump = right.pressure - left.pressure;
  const double densityJump = right.density - left.density;
  const double roeDensity = leftRoot * rightRoot;
  const double pressurePart = pressureJump / soundSquared;
  const double velocityPart = roeDensity * (velocityJump / sound);
  const std::array<double, 3> amplitudes{
      0.5 * pressurePart - 0.5 * velocityPart,
      densityJump - pressurePart,
      0.5 * pressurePart + 0.5 * velocityPart};
  const std::array<EulerConservativeState, 3> eigenvectors{{
      {1.0, velocity - sound, enthalpy - velocity * sound},
      {1.0, velocity, kineticEnergy},
      {1.0, velocity + sound, enthalpy + velocity * sound}
  }};

  std::array<double, 3> speedMagnitudes{
      std::abs(velocity - sound), std::abs(velocity), std::abs(velocity + sound)};
  // CHECK: ENTROPY_FIX
  if (entropyFix_) {
    speedMagnitudes[0] = entropyFixedSpeed(velocity - sound,
        left.velocity - leftSound, right.velocity - rightSound);
    speedMagnitudes[2] = entropyFixedSpeed(velocity + sound,
        left.velocity + leftSound, right.velocity + rightSound);
  }

  // Полусумма физических потоков минус численная вязкость, формула (17.12).
  EulerFlux result{0.5 * leftFlux.mass + 0.5 * rightFlux.mass,
                   0.5 * leftFlux.momentum + 0.5 * rightFlux.momentum,
                   0.5 * leftFlux.energy + 0.5 * rightFlux.energy};
  for (std::size_t k = 0; k < amplitudes.size(); ++k) {
    if (!std::isfinite(amplitudes[k]) || !std::isfinite(speedMagnitudes[k]) ||
        !std::isfinite(eigenvectors[k].energy))
      throw std::runtime_error("Non-finite Roe wave " + std::to_string(k + 1));
    const double contribution = (0.5 * speedMagnitudes[k]) * amplitudes[k];
    result.mass -= contribution * eigenvectors[k].density;
    result.momentum -= contribution * eigenvectors[k].momentum;
    result.energy -= contribution * eigenvectors[k].energy;
  }
  if (!std::isfinite(result.mass) || !std::isfinite(result.momentum) ||
      !std::isfinite(result.energy))
    throw std::runtime_error("Non-finite Roe flux");

  const double signalSpeed = std::max({std::abs(left.velocity) + leftSound,
                                       std::abs(right.velocity) + rightSound,
                                       std::abs(velocity) + sound});
  if (!std::isfinite(signalSpeed))
    throw std::runtime_error("Non-finite Roe signal speed");
  return {result, signalSpeed};
}
