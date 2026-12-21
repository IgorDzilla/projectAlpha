#pragma once

#include "TransportOperator.hpp"

// Противопоточная схема при положительной скорости.
// CHECK: LIN_UPWIND
inline double upwindRate(double left, double cell, double speed, double dx) {
  return speed * (left - cell) / dx;
}

class TransportUpwind1D final : public TransportOperator1D {
 public:
  TransportUpwind1D(const CartesianMesh<1>& mesh, TransportEquation1D model,
                    double cfl)
      : TransportOperator1D(mesh, model, cfl, TransportScheme::Upwind) {}
  TransportUpwind1D(const CartesianMesh<1>&&, TransportEquation1D,
                    double) = delete;
};
