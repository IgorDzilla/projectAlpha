#pragma once

#include "../fluxes/RiemannFlux.hpp"

// Приближённый поток на неподвижной грани между состояниями left и right.
class RoeRiemannSolver final : public RiemannFlux {
 public:
  // Режим без поправки нужен для сравнения на трансзвуковом разрежении.
  explicit RoeRiemannSolver(double gamma = 1.4, bool entropyFix = true);

  FaceFluxResult operator()(const EulerPrimitiveState& left,
                            const EulerPrimitiveState& right) const override;

  // Для локальных расчётов, которым нужен только поток.
  EulerFlux flux(const EulerPrimitiveState& left,
                 const EulerPrimitiveState& right) const {
    return (*this)(left, right).flux;
  }

  std::uint64_t riemannSolves() const noexcept override { return solves_; }
  std::optional<std::uint64_t> physicalFluxesPerSolve() const noexcept override { return 2; }

 private:
  mutable std::uint64_t solves_ = 0;
  bool entropyFix_;
};
