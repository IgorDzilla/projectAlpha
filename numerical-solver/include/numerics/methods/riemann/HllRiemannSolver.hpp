#pragma once

#include "numerics/methods/fluxes/RiemannFlux.hpp"

enum class HllSpeedEstimate { Davis, Einfeldt, Toro };

struct HllWaveSpeeds {
  double left;
  double right;
};

class HllRiemannSolver final : public RiemannFlux {
 public:
  explicit HllRiemannSolver(double gamma = 1.4,
                            HllSpeedEstimate estimate = HllSpeedEstimate::Einfeldt);

  // Оценки скоростей двух крайних волн. Их также можно использовать в HLLC.
  HllWaveSpeeds waveSpeeds(const EulerPrimitiveState& left,
                           const EulerPrimitiveState& right) const;

  FaceFluxResult operator()(const EulerPrimitiveState& left,
                            const EulerPrimitiveState& right) const override;

  EulerFlux flux(const EulerPrimitiveState& left, const EulerPrimitiveState& right) const {
    return (*this)(left, right).flux;
  }

  std::uint64_t riemannSolves() const noexcept override { return solves_; }

 private:
  mutable std::uint64_t solves_ = 0;
  HllSpeedEstimate estimate_;
};
