#include "numerics/methods/riemann/HllcRiemannSolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

HllcRiemannSolver::HllcRiemannSolver(double gamma) : RiemannFlux(gamma) {}

// CHECK: RIEMANN_HLLC
FaceFluxResult HllcRiemannSolver::operator()(const EulerPrimitiveState& left,
                                             const EulerPrimitiveState& right) const {
  ++solves_;
  const auto fluxL = gas_.physicalFlux(left), fluxR = gas_.physicalFlux(right);
  const auto qL = gas_.toConservative(left), qR = gas_.toConservative(right);
  const double aL = gas_.soundSpeed(left), aR = gas_.soundSpeed(right);
  const double g1 = gas_.gamma() - 1;

  // Скорости крайних волн по Эйнфельдту (19.5) со средними Роу.
  const double rootL = std::sqrt(left.density), rootR = std::sqrt(right.density);
  const double u = (rootL * left.velocity + rootR * right.velocity) / (rootL + rootR);
  const double hL = (qL.energy + left.pressure) / left.density;
  const double hR = (qR.energy + right.pressure) / right.density;
  const double h = (rootL * hL + rootR * hR) / (rootL + rootR);
  const double a = std::sqrt(std::max(0.0, g1 * (h - 0.5 * u * u)));
  const double sL = std::min(left.velocity - aL, u - a);
  const double sR = std::max(right.velocity + aR, u + a);
  const double signal = std::max(std::abs(sL), std::abs(sR));
  if (sL >= 0) return {fluxL, signal};
  if (sR <= 0) return {fluxR, signal};

  // Скорость контактного разрыва из равенства давлений в звёздной области.
  const double mL = left.density * (sL - left.velocity);
  const double mR = right.density * (sR - right.velocity);
  const double star = (right.pressure - left.pressure + mL * left.velocity - mR * right.velocity) / (mL - mR);
  if (!std::isfinite(star)) throw std::runtime_error("HLLC contact speed is not finite");

  // (20.5)-(20.6): F*_K = F_K + S_K (U*_K - U_K).
  const auto starFlux = [&](const EulerPrimitiveState& w, const EulerConservativeState& q,
                            const EulerFlux& f, double s) {
    const double factor = w.density * (s - w.velocity) / (s - star);
    const double energy = factor * (q.energy / w.density +
        (star - w.velocity) * (star + w.pressure / (w.density * (s - w.velocity))));
    return EulerFlux{f.mass + s * (factor - q.density),
                     f.momentum + s * (factor * star - q.momentum),
                     f.energy + s * (energy - q.energy)};
  };
  return {star >= 0 ? starFlux(left, qL, fluxL, sL) : starFlux(right, qR, fluxR, sR), signal};
}
