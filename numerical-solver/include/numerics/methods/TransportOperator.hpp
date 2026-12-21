#pragma once

#include "../models/Transport.hpp"
#include "SpatialOperator.hpp"
#include "reconstruction/TVDLimiter.hpp"

enum class TransportScheme {
  Upwind,
  LaxFriedrichs,
  LaxWendroff,
  BeamWarming,
  TVD
};

// Общие сетка, периодические границы и ограничение шага для переноса вправо.
class TransportOperator1D : public SpatialOperator<1> {
 public:
  TransportOperator1D(const CartesianMesh<1>& mesh, TransportEquation1D model,
                      double cfl, TransportScheme scheme,
                      TVDLimiter limiter = TVDLimiter::Minmod);
  TransportOperator1D(const CartesianMesh<1>&&, TransportEquation1D, double,
                      TransportScheme,
                      TVDLimiter = TVDLimiter::Minmod) = delete;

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
};
