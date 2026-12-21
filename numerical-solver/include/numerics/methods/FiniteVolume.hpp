#pragma once

#include "SpatialOperator.hpp"
#include "schemes/EulerFaceScheme.hpp"
#include <memory>
#include "fluxes/RiemannFlux.hpp"
#include "riemann/ExactEulerRiemannSolver.hpp"
#include "../models/EulerState.hpp"

/* Оператор конечных объёмов для средних газодинамических U по ячейкам.
 * Собирает состояния граней и локальные потоки, но не обновляет время.
 */
class FiniteVolume final : public SpatialOperator<1> {
 public:
  // Модель газа берём из потока, чтобы на гранях и в ячейках совпадал gamma.
  FiniteVolume(const CartesianMesh<1>& mesh, std::unique_ptr<RiemannFlux> flux,
               double cfl = 0.4,
               std::unique_ptr<EulerFaceScheme> scheme = std::make_unique<GodunovScheme>(),
               EulerBoundary boundary = EulerBoundary::Transmissive);
  FiniteVolume(const CartesianMesh<1>&&, std::unique_ptr<RiemannFlux>, double = 0.4,
               std::unique_ptr<EulerFaceScheme> = {}, EulerBoundary = EulerBoundary::Transmissive) = delete;

  // Сокращённая форма для точного потока.
  FiniteVolume(const CartesianMesh<1>& mesh, double gamma = 1.4,
               double cfl = 0.4, ExactRiemannOptions options = {},
               std::unique_ptr<EulerFaceScheme> scheme = std::make_unique<GodunovScheme>(),
               EulerBoundary boundary = EulerBoundary::Transmissive);
  FiniteVolume(const CartesianMesh<1>&&, double = 1.4,
               double = 0.4, ExactRiemannOptions = {},
               std::unique_ptr<EulerFaceScheme> = {}, EulerBoundary = EulerBoundary::Transmissive) = delete;
  /*
   * Проверяет структуру и физическую допустимость каждой ячейки.
   */
  void validate(const State<1>& state) const override;
  /*
   * Возвращает оценку dt по максимальной скорости |u|+a.
   */
  double maxExplicitEulerStep(const State<1>& state) const override;
  /*
   * Вычисляет мгновенную правую часть при dt=0.
   */
  void evaluate(const State<1>& state, State<1>::Fields& rates) const override;

  /*
   * Вычисляет dU/dt при фактическом dt для предиктора схемы.
   */
  void evaluateForStep(const State<1>& state, double dt, State<1>::Fields& rates) const override;
  /*
   * Возвращает число замен нефизичной реконструкции на среднее ячейки.
   */
  std::size_t replacements() const noexcept { return replacements_; }
  std::uint64_t riemannSolves() const noexcept { return flux_->riemannSolves(); }
  std::uint64_t physicalFluxEvaluations() const noexcept {
    // Потоки корректора и потоки предиктора ГКР считаются в разных объектах.
    return flux_->physicalFluxEvaluations() + gas_.physicalFluxEvaluations();
  }

 private:
  const CartesianMesh<1>& mesh_;
  EulerEquations gas_;
  std::unique_ptr<RiemannFlux> flux_;
  double cfl_;
  std::unique_ptr<EulerFaceScheme> scheme_;
  EulerBoundary boundary_;
  mutable std::size_t replacements_ = 0;
};
