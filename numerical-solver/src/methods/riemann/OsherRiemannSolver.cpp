#include "numerics/methods/riemann/OsherRiemannSolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
struct AcousticPoint {
  EulerPrimitiveState state;
  double soundSpeed;
};

void addFluxDifference(EulerFlux& result, const EulerEquations& gas,
                       const EulerPrimitiveState& from, const EulerPrimitiveState& to) {
  const auto fromFlux = gas.physicalFlux(from);
  const auto toFlux = gas.physicalFlux(to);
  result.mass += toFlux.mass - fromFlux.mass;
  result.momentum += toFlux.momentum - fromFlux.momentum;
  result.energy += toFlux.energy - fromFlux.energy;
}

// На изоэнтропической дуге a/a_0 = (rho/rho_0)^((gamma-1)/2).
EulerPrimitiveState sonicState(const AcousticPoint& from, int direction, double gamma) {
  const double sonicSound = (2.0 * from.soundSpeed
      - direction * (gamma - 1.0) * from.state.velocity) / (gamma + 1.0);
  const double ratio = sonicSound / from.soundSpeed;
  return {from.state.density * std::pow(ratio, 2.0 / (gamma - 1.0)),
          -direction * sonicSound,
          from.state.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
}

// К F_L прибавляем интеграл A^- dQ. На части дуги с lambda < 0
// этот интеграл равен разности физических потоков на её концах.
void addAcousticContribution(EulerFlux& result, const EulerEquations& gas,
                             const AcousticPoint& from, const AcousticPoint& to,
                             int direction) {
  const double fromSpeed = from.state.velocity + direction * from.soundSpeed;
  const double toSpeed = to.state.velocity + direction * to.soundSpeed;
  if (!std::isfinite(fromSpeed) || !std::isfinite(toSpeed))
    throw std::runtime_error("Non-finite Osher acoustic wave speed");
  if (fromSpeed >= 0.0 && toSpeed >= 0.0)
    return;

  if (fromSpeed <= 0.0 && toSpeed <= 0.0) {
    addFluxDifference(result, gas, from.state, to.state);
    return;
  }

  // При смене знака оставляем только участок между звуковой точкой
  // и тем концом дуги, на котором характеристика идёт влево.
  const auto sonic = sonicState(from, direction, gas.gamma());
  if (fromSpeed < 0.0)
    addFluxDifference(result, gas, from.state, sonic);
  else
    addFluxDifference(result, gas, sonic, to.state);
}
}

OsherRiemannSolver::OsherRiemannSolver(double gamma, OsherOrdering ordering)
    : RiemannFlux(gamma), ordering_(ordering) {
  if (ordering != OsherOrdering::P && ordering != OsherOrdering::O)
    throw std::invalid_argument("Unknown Osher path ordering");
}

// CHECK: RIEMANN_OSHER
FaceFluxResult OsherRiemannSolver::operator()(const EulerPrimitiveState& left,
                                  const EulerPrimitiveState& right) const {
  ++solves_;
  const double leftSound = gas_.soundSpeed(left);
  const double rightSound = gas_.soundSpeed(right);

  const double inputSignal = std::max(std::abs(left.velocity) + leftSound,
                                     std::abs(right.velocity) + rightSound);
  if (!std::isfinite(inputSignal))
    throw std::runtime_error("Non-finite Osher signal speed");

  // Точный поток для одиночного контакта, включая неподвижный.
  if (left.velocity == right.velocity && left.pressure == right.pressure)
    return {gas_.physicalFlux(left.velocity >= 0.0 ? left : right), inputSignal};

  const double gamma = gas_.gamma();
  const double beta = (gamma - 1.0) / (2.0 * gamma);
  const double acousticFactor = 2.0 / (gamma - 1.0);
  const int leftDirection = ordering_ == OsherOrdering::P ? -1 : 1;
  const int rightDirection = -leftDirection;

  // На каждой дуге a(p) = a_0 (p/p_0)^beta и
  // u(p) = u_0 + direction * 2/(gamma-1) * (a(p)-a_0).
  // Равенство скоростей у контакта задаёт сумму двух значений a(pStar).
  const double soundSum = leftSound + rightSound
      + leftDirection * ((right.velocity - left.velocity) / acousticFactor);
  if (!std::isfinite(soundSum) || soundSum <= 0.0)
    throw std::domain_error("Osher path has no positive intermediate pressure");

  // Для a(p) = C p^beta храним log(C) и выделяем больший коэффициент,
  // чтобы при поиске pStar не делить очень большие или малые давления.
  const double logLeftPressure = std::log(left.pressure);
  const double logRightPressure = std::log(right.pressure);
  const double logLeftScale = std::log(leftSound) - beta * logLeftPressure;
  const double logRightScale = std::log(rightSound) - beta * logRightPressure;
  const double logScaleSum = std::max(logLeftScale, logRightScale)
      + std::log1p(std::exp(-std::abs(logLeftScale - logRightScale)));
  const double logPressure = (std::log(soundSum) - logScaleSum) / beta;
  const double pressure = std::exp(logPressure);
  const double starLeftSound = soundSum * std::exp(logLeftScale - logScaleSum);
  const double starRightSound = soundSum * std::exp(logRightScale - logScaleSum);
  if (!(pressure > 0.0) || !std::isfinite(pressure) ||
      !(starLeftSound > 0.0) || !(starRightSound > 0.0))
    throw std::runtime_error("Invalid Osher intermediate pressure or sound speed");

  const double starLeftVelocity = left.velocity
      + leftDirection * acousticFactor * (starLeftSound - leftSound);
  const double starRightVelocity = right.velocity
      + rightDirection * acousticFactor * (starRightSound - rightSound);
  const double velocity = 0.5 * starLeftVelocity + 0.5 * starRightVelocity;
  const AcousticPoint starLeft{
      {std::exp(std::log(left.density) + (logPressure - logLeftPressure) / gamma),
       velocity, pressure}, starLeftSound};
  const AcousticPoint starRight{
      {std::exp(std::log(right.density) + (logPressure - logRightPressure) / gamma),
       velocity, pressure}, starRightSound};
  gas_.validate(starLeft.state);
  gas_.validate(starRight.state);

  const double signal = std::max({inputSignal, std::abs(velocity) + starLeftSound,
                                 std::abs(velocity) + starRightSound});
  if (!std::isfinite(signal))
    throw std::runtime_error("Non-finite Osher signal speed");

  auto result = gas_.physicalFlux(left);
  addAcousticContribution(result, gas_, {left, leftSound}, starLeft, leftDirection);
  if (velocity < 0.0)
    addFluxDifference(result, gas_, starLeft.state, starRight.state);
  addAcousticContribution(result, gas_, starRight, {right, rightSound}, rightDirection);

  if (!std::isfinite(result.mass) || !std::isfinite(result.momentum) ||
      !std::isfinite(result.energy))
    throw std::runtime_error("Non-finite Osher flux");
  return {result, signal};
}
