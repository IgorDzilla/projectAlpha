#include "numerics/methods/riemann/HllcRiemannSolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
// (20.2), (20.5), (20.6) для той стороны контакта, на которой находится грань.
EulerFlux starFlux(const EulerEquations& gas, const EulerPrimitiveState& side,
                   double waveSpeed, double contactSpeed, double massThroughWave) {
  const auto state = gas.toConservative(side);
  const double starDensity = massThroughWave / (waveSpeed - contactSpeed);
  const double specificEnergy = state.energy / state.density;
  const double starSpecificEnergy = specificEnergy + (contactSpeed - side.velocity)
      * (contactSpeed + side.pressure / massThroughWave);

  const EulerConservativeState star{
      starDensity, starDensity * contactSpeed, starDensity * starSpecificEnergy};
  // Проверяем плотность и давление по уравнению состояния для Q_*.
  gas.toPrimitive(star);

  const auto physicalFlux = gas.physicalFlux(side);
  const EulerFlux result{
      physicalFlux.mass + waveSpeed * (star.density - state.density),
      physicalFlux.momentum + waveSpeed * (star.momentum - state.momentum),
      physicalFlux.energy + waveSpeed * (star.energy - state.energy)};
  if (!std::isfinite(result.mass) || !std::isfinite(result.momentum) ||
      !std::isfinite(result.energy))
    throw std::runtime_error("Non-finite HLLC flux");
  return result;
}
}

HllcRiemannSolver::HllcRiemannSolver(double gamma, HllSpeedEstimate estimate)
    : RiemannFlux(gamma), hll_(gamma, estimate) {}

// CHECK: RIEMANN_HLLC
FaceFluxResult HllcRiemannSolver::operator()(const EulerPrimitiveState& left,
                                const EulerPrimitiveState& right) const {
  ++solves_;
  const auto [leftSpeed, rightSpeed] = hll_.waveSpeeds(left, right);
  const double signal = std::max(std::abs(leftSpeed), std::abs(rightSpeed));
  if (leftSpeed >= 0.0)
    return {gas_.physicalFlux(left), signal};
  if (rightSpeed <= 0.0)
    return {gas_.physicalFlux(right), signal};

  // Поток массы относительно каждой крайней волны, m_K = rho_K * (S_K - u_K).
  const double leftMass = left.density * (leftSpeed - left.velocity);
  const double rightMass = right.density * (rightSpeed - right.velocity);
  const double massDifference = leftMass - rightMass;
  if (!std::isfinite(massDifference) || !(leftMass < 0.0 && rightMass > 0.0))
    throw std::runtime_error("Invalid HLLC mass flux through the outer waves");

  // (20.4): равенство давлений по обе стороны контакта.
  // Делим массовые потоки до умножения на скорости, чтобы не переполнять числитель.
  const double contactSpeed = (right.pressure - left.pressure) / massDifference
      + (leftMass / massDifference) * left.velocity
      - (rightMass / massDifference) * right.velocity;
  if (!(leftSpeed < contactSpeed && contactSpeed < rightSpeed))
    throw std::runtime_error("HLLC contact speed must lie between the outer waves");

  if (contactSpeed >= 0.0)
    return {starFlux(gas_, left, leftSpeed, contactSpeed, leftMass), signal};
  return {starFlux(gas_, right, rightSpeed, contactSpeed, rightMass), signal};
}
