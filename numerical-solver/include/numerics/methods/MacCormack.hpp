#pragma once

#include "EulerDiagnostics.hpp"
#include "SpatialOperator.hpp"
#include "schemes/EulerFaceScheme.hpp"
#include "../models/EulerState.hpp"

/* Схема Мак-Кормака (§23) для уравнений Эйлера: предиктор и корректор без задачи Римана
 * и искусственная вязкость по датчику давления (23.17)-(23.18).
 * Шаг записан в консервативной форме (23.16); оператор возвращает (U^{n+1}-U^n)/dt,
 * поэтому используется только с явным Эйлером и фактическим dt.
 */
class MacCormackEuler final : public SpatialOperator<1>, public EulerDiagnostics {
 public:
  // kappa = 0 отключает вязкость; alternate меняет направления разностей на нечётных шагах.
  MacCormackEuler(const CartesianMesh<1>& mesh, double gamma, double cfl, double kappa = 1.0,
                  bool alternate = false, EulerBoundary boundary = EulerBoundary::Transmissive);
  MacCormackEuler(const CartesianMesh<1>&&, double, double, double = 1.0, bool = false,
                  EulerBoundary = EulerBoundary::Transmissive) = delete;

  void onStepAccepted(std::size_t n) noexcept override { steps_ = n; }
  void validate(const State<1>& state) const override;
  double maxExplicitEulerStep(const State<1>& state) const override;
  void evaluate(const State<1>& state, State<1>::Fields& rates) const override;
  void evaluateForStep(const State<1>& state, double dt, State<1>::Fields& rates) const override;

  std::uint64_t physicalFluxEvaluations() const noexcept override {
    return gas_.physicalFluxEvaluations() + predictedFluxes_;
  }
  std::size_t ghostCells() const override { return 2; }
  // Узловые потоки за шаг: n+4 на слое n и n+1 по предварительным значениям.
  std::uint64_t fluxesPerStep() const noexcept { return 2 * mesh_.cellCount() + 5; }
  // Минимум по физическим ячейкам последнего предиктора, до коррекции.
  double minPredictorPressure() const noexcept { return minPredictorPressure_; }
  // Число граней, на которых вязкость достигла предела 1/4.
  std::size_t saturatedFaces() const noexcept { return saturated_; }

 private:
  const CartesianMesh<1>& mesh_;
  EulerEquations gas_;
  double cfl_, kappa_;
  bool alternate_;
  EulerBoundary boundary_;
  std::size_t steps_ = 0;
  mutable double minPredictorPressure_ = 0;
  mutable std::size_t saturated_ = 0;
  mutable std::uint64_t predictedFluxes_ = 0;
};
