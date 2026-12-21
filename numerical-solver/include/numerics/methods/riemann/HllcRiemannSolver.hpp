#pragma once

#include "../fluxes/RiemannFlux.hpp"

/* Поток HLLC (§20): две крайние волны со скоростями Эйнфельдта (19.5)
 * и восстановленный контактный разрыв между ними.
 */
class HllcRiemannSolver final : public RiemannFlux {
 public:
  explicit HllcRiemannSolver(double gamma = 1.4);

  FaceFluxResult operator()(const EulerPrimitiveState& left,
                            const EulerPrimitiveState& right) const override;

  std::uint64_t riemannSolves() const noexcept override { return solves_; }
  std::uint64_t physicalFluxesPerSolve() const noexcept override { return 2; }

 private:
  mutable std::uint64_t solves_ = 0;
};
