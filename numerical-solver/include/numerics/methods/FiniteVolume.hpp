#pragma once

#include "SpatialOperator.hpp"
#include "schemes/EulerFaceScheme.hpp"
#include <memory>
#include "fluxes/GodunovFlux.hpp"
#include "../models/EulerState.hpp"

// Одномерный оператор конечных объёмов для средних Эйлера.
class FiniteVolume final : public SpatialOperator<1> {
 public:
  FiniteVolume(const CartesianMesh<1>& mesh, double gamma = 1.4,
               double cfl = 0.4, ExactRiemannOptions options = {},
               std::unique_ptr<EulerFaceScheme> scheme = std::make_unique<GodunovScheme>(),
               EulerBoundary boundary = EulerBoundary::Transmissive);
  FiniteVolume(const CartesianMesh<1>&&, double = 1.4,
               double = 0.4, ExactRiemannOptions = {},
               std::unique_ptr<EulerFaceScheme> = {}, EulerBoundary = EulerBoundary::Transmissive) = delete;
  void validate(const State<1>& state) const override;
  double maxExplicitEulerStep(const State<1>& state) const override;
  void evaluate(const State<1>& state, State<1>::Fields& rates) const override;

  void evaluateForStep(const State<1>& state, double dt, State<1>::Fields& rates) const override;
  std::size_t replacements() const noexcept { return replacements_; }

 private:
  const CartesianMesh<1>& mesh_;
  EulerEquations gas_;
  GodunovFlux flux_;
  double cfl_;
  std::unique_ptr<EulerFaceScheme> scheme_;
  EulerBoundary boundary_;
  mutable std::size_t replacements_ = 0;
};
