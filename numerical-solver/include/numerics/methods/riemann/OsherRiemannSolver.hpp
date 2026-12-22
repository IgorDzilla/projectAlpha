#pragma once

#include "numerics/methods/fluxes/RiemannFlux.hpp"

enum class OsherOrdering { P, O };

// Поток Ошера — Соломона через неподвижную грань.
class OsherRiemannSolver final : public RiemannFlux {
 public:
  // P: семейства 1 -> 2 -> 3. O: семейства 3 -> 2 -> 1.
  explicit OsherRiemannSolver(double gamma = 1.4,
                              OsherOrdering ordering = OsherOrdering::P);

  FaceFluxResult operator()(const EulerPrimitiveState& left,
                            const EulerPrimitiveState& right) const override;

  EulerFlux flux(const EulerPrimitiveState& left, const EulerPrimitiveState& right) const {
    return (*this)(left, right).flux;
  }

  std::uint64_t riemannSolves() const noexcept override { return solves_; }

 private:
  mutable std::uint64_t solves_ = 0;
  OsherOrdering ordering_;
};
