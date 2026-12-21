#pragma once

#include "../models/Transport.hpp"
#include "SpatialOperator.hpp"
#include "reconstruction/LimitReconstruction.hpp"
#include "reconstruction/TVDLimiter.hpp"

enum class TransportScheme {
  Upwind,
  LaxFriedrichs,
  LaxWendroff,
  BeamWarming,
  TVD,
  // Кусочно-линейная реконструкция с приращениями s_i (§15б.3).
  Slopes,
  // Предиктор и корректор (23.11); для линейного потока совпадает с Лаксом — Вендроффом.
  MacCormack
};

struct TransportSlopes {
  reconstruction::SlopeStart start = reconstruction::SlopeStart::Minmod;
  reconstruction::SlopeLimit limit = reconstruction::SlopeLimit::None;
};

// Общие сетка, периодические границы и ограничение шага для переноса вправо.
class TransportOperator1D : public SpatialOperator<1> {
 public:
  TransportOperator1D(const CartesianMesh<1>& mesh, TransportEquation1D model,
                      double cfl, TransportScheme scheme,
                      TVDLimiter limiter = TVDLimiter::Minmod,
                      TransportSlopes slopes = {}, bool alternate = false);
  TransportOperator1D(const CartesianMesh<1>&&, TransportEquation1D, double,
                      TransportScheme, TVDLimiter = TVDLimiter::Minmod,
                      TransportSlopes = {}, bool = false) = delete;

  // Проходы предельной реконструкции: сумма и максимум по вызовам.
  std::size_t reconstructions() const noexcept { return reconstructions_; }
  std::size_t totalPasses() const noexcept { return totalPasses_; }
  std::size_t maxPasses() const noexcept { return maxPasses_; }

  void onStepAccepted(std::size_t n) noexcept override { steps_ = n; }
  void validate(const State<1>& state) const override;
  double maxExplicitEulerStep(const State<1>& state) const override;
  void evaluate(const State<1>& state, State<1>::Fields& rates) const override;
  void evaluateForStep(const State<1>& state, double dt,
                       State<1>::Fields& rates) const override;

 private:
  const CartesianMesh<1>& mesh_;
  TransportEquation1D model_;
  double limit_;
  TransportScheme scheme_;
  TVDLimiter limiter_;
  TransportSlopes slopes_;
  bool alternate_;
  std::size_t steps_ = 0;
  mutable std::size_t reconstructions_ = 0, totalPasses_ = 0, maxPasses_ = 0;
};
