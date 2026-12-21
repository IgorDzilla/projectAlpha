#pragma once

#include "SpatialOperator.hpp"

enum class HopfScheme { Upwind, MacCormack };

/* Уравнение Хопфа u_t + (u²/2)_x = 0 на периодической сетке (§23.14).
 * Значения хранятся в узлах — центрах ячеек; dt = C dx / max|u| пересчитывается по слою.
 */
class HopfOperator1D final : public SpatialOperator<1> {
 public:
  HopfOperator1D(const CartesianMesh<1>& mesh, double cfl, HopfScheme scheme,
                 bool alternate = false);
  HopfOperator1D(const CartesianMesh<1>&&, double, HopfScheme, bool = false) = delete;

  void onStepAccepted(std::size_t n) noexcept override { steps_ = n; }
  void validate(const State<1>& state) const override;
  double maxExplicitEulerStep(const State<1>& state) const override;
  void evaluate(const State<1>& state, State<1>::Fields& rates) const override;
  void evaluateForStep(const State<1>& state, double dt, State<1>::Fields& rates) const override;

 private:
  const CartesianMesh<1>& mesh_;
  double cfl_;
  HopfScheme scheme_;
  bool alternate_;
  std::size_t steps_ = 0;
};
