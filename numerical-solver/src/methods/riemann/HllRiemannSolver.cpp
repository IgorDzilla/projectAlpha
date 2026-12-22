#include "numerics/methods/riemann/HllRiemannSolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
// Оценка давления (15.18) и множитель скорости ударной волны (19.6).
double acousticPressure(const EulerPrimitiveState& left, const EulerPrimitiveState& right,
                        double leftSound, double rightSound) {
  const double leftImpedance = left.density * leftSound;
  const double rightImpedance = right.density * rightSound;
  const double sum = leftImpedance + rightImpedance;
  if (!std::isfinite(sum) || sum <= 0.0)
    throw std::runtime_error("Invalid acoustic impedance for HLL pressure estimate");
  const double leftFraction = rightImpedance / sum;
  const double rightFraction = leftImpedance / sum;
  const double pressure = leftFraction * left.pressure + rightFraction * right.pressure
      + (leftFraction * leftImpedance) * (left.velocity - right.velocity);
  if (!std::isfinite(pressure))
    throw std::runtime_error("Non-finite HLL pressure estimate");
  return pressure;
}

double pressureWaveFactor(double pressure, double sidePressure, double gamma) {
  if (pressure <= sidePressure)
    return 1.0;
  return std::sqrt(1.0 + (0.5 + 0.5 / gamma) * (pressure / sidePressure - 1.0));
}
}

HllRiemannSolver::HllRiemannSolver(double gamma, HllSpeedEstimate estimate)
    : RiemannFlux(gamma), estimate_(estimate) {
  if (estimate != HllSpeedEstimate::Davis && estimate != HllSpeedEstimate::Einfeldt &&
      estimate != HllSpeedEstimate::Toro)
    throw std::invalid_argument(
        "Unknown HLL wave speed estimate. Available estimates: Davis, Einfeldt, Toro");
}

HllWaveSpeeds HllRiemannSolver::waveSpeeds(const EulerPrimitiveState& left,
                                         const EulerPrimitiveState& right) const {
  const double leftSound = gas_.soundSpeed(left);
  const double rightSound = gas_.soundSpeed(right);
  HllWaveSpeeds speeds{};

  switch (estimate_) {
    case HllSpeedEstimate::Davis:  // (19.4)
      speeds = {std::min(left.velocity - leftSound, right.velocity - rightSound),
                std::max(left.velocity + leftSound, right.velocity + rightSound)};
      break;

    case HllSpeedEstimate::Einfeldt: {  // (19.5)
      const double leftRoot = std::sqrt(left.density);
      const double rightRoot = std::sqrt(right.density);
      const double leftWeight = leftRoot / (leftRoot + rightRoot);
      const double rightWeight = rightRoot / (leftRoot + rightRoot);
      const double roeVelocity = leftWeight * left.velocity + rightWeight * right.velocity;
      // Раскрытая формула a_roe^2 из (17.8), как в решателе Роу.
      const double weightedJump = std::sqrt(leftWeight * rightWeight)
          * (right.velocity - left.velocity);
      const double roeSoundSquared = (leftWeight * leftSound) * leftSound
          + (rightWeight * rightSound) * rightSound
          + (0.5 * (gas_.gamma() - 1.0) * weightedJump) * weightedJump;
      if (!std::isfinite(roeSoundSquared) || roeSoundSquared <= 0.0)
        throw std::runtime_error("Invalid Roe sound speed for HLL");

      const double roeSound = std::sqrt(roeSoundSquared);
      speeds = {std::min(left.velocity - leftSound, roeVelocity - roeSound),
                std::max(right.velocity + rightSound, roeVelocity + roeSound)};
      break;
    }

    case HllSpeedEstimate::Toro: {  // (19.6)
      const double pressure = acousticPressure(left, right, leftSound, rightSound);
      speeds = {left.velocity - leftSound * pressureWaveFactor(pressure, left.pressure, gas_.gamma()),
                right.velocity + rightSound * pressureWaveFactor(pressure, right.pressure, gas_.gamma())};
      break;
    }
  }

  if (!std::isfinite(speeds.left) || !std::isfinite(speeds.right) || speeds.left >= speeds.right)
    throw std::runtime_error("HLL requires finite wave speeds S_L < S_R");
  return speeds;
}

// CHECK: RIEMANN_HLL
FaceFluxResult HllRiemannSolver::operator()(const EulerPrimitiveState& left,
                                const EulerPrimitiveState& right) const {
  ++solves_;
  const auto [leftSpeed, rightSpeed] = waveSpeeds(left, right);
  const double signal = std::max(std::abs(leftSpeed), std::abs(rightSpeed));
  if (leftSpeed >= 0.0)
    return {gas_.physicalFlux(left), signal};
  if (rightSpeed <= 0.0)
    return {gas_.physicalFlux(right), signal};

  // Средняя ветвь (19.3). Сначала делим скорости на ширину сектора,
  // чтобы не вычислять произведение S_L*S_R до деления.
  const double width = rightSpeed - leftSpeed;
  if (!std::isfinite(width))
    throw std::runtime_error("HLL wave speed interval overflow");
  const double leftWeight = rightSpeed / width;
  const double rightWeight = -leftSpeed / width;
  const double jumpFactor = leftSpeed * leftWeight;
  const auto leftFlux = gas_.physicalFlux(left);
  const auto rightFlux = gas_.physicalFlux(right);
  const auto leftState = gas_.toConservative(left);
  const auto rightState = gas_.toConservative(right);

  const EulerFlux result{
      leftWeight * leftFlux.mass + rightWeight * rightFlux.mass
          + jumpFactor * (rightState.density - leftState.density),
      leftWeight * leftFlux.momentum + rightWeight * rightFlux.momentum
          + jumpFactor * (rightState.momentum - leftState.momentum),
      leftWeight * leftFlux.energy + rightWeight * rightFlux.energy
          + jumpFactor * (rightState.energy - leftState.energy)};
  if (!std::isfinite(result.mass) || !std::isfinite(result.momentum) ||
      !std::isfinite(result.energy))
    throw std::runtime_error("Non-finite HLL flux");
  return {result, signal};
}
