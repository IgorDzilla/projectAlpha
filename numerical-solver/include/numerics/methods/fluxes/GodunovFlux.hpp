#pragma once

#include "RiemannFlux.hpp"
#include "../riemann/ExactEulerRiemannSolver.hpp"

using GodunovFaceResult = FaceFluxResult;

// Поток через одну неподвижную грань. Сетки и цикла по времени здесь нет.
class GodunovFlux final : public RiemannFlux {
 public:
  /*
   * Создаёт локальный поток с газовой моделью и точным решателем.
   */
  explicit GodunovFlux(double gamma = 1.4, ExactRiemannOptions options = {})
      : RiemannFlux(gamma), riemann_(gamma, options) {}

  /* Решает локальный разрыв и возвращает поток через неподвижную грань.
   * Получает состояния, подготовленные EulerFaceScheme для этой грани.
   */
  GodunovFaceResult operator()(const EulerPrimitiveState& left,
                              const EulerPrimitiveState& right) const override {
    // solve() находит волны; sample(S=0) выбирает состояние на грани.
    const auto solution = riemann_.solve(left, right);
    return {gas_.physicalFlux(riemann_.sample(solution, 0.0)), solution.signalSpeed};
  }

  std::uint64_t riemannSolves() const noexcept override { return riemann_.riemannSolves(); }
  std::optional<std::uint64_t> physicalFluxesPerSolve() const noexcept override { return 1; }

 private:
  ExactEulerRiemannSolver riemann_;
};
