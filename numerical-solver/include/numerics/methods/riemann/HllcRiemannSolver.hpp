#pragma once

#include "numerics/methods/riemann/HllRiemannSolver.hpp"

// Приближённый поток на неподвижной грани с учётом контактной волны.
class HllcRiemannSolver final : public RiemannFlux {
 public:
  explicit HllcRiemannSolver(double gamma = 1.4,
                             HllSpeedEstimate estimate = HllSpeedEstimate::Einfeldt);

  FaceFluxResult operator()(const EulerPrimitiveState& left,
                            const EulerPrimitiveState& right) const override;

  EulerFlux flux(const EulerPrimitiveState& left, const EulerPrimitiveState& right) const {
    return (*this)(left, right).flux;
  }

  std::uint64_t riemannSolves() const noexcept override { return solves_; }
  std::optional<std::uint64_t> physicalFluxesPerSolve() const noexcept override { return 1; }

 private:
  mutable std::uint64_t solves_ = 0;
  HllRiemannSolver hll_;
};
