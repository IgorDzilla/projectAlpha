#pragma once

#include "numerics/models/CrossState.hpp"
#include "numerics/models/EulerEquations.hpp"

enum class CrossBoundary { Pressure, Wall };

struct CrossProblem1D {
  EulerEquations gas;
  EulerPrimitiveState left, right;
  double xMin, xMax, discontinuity;
  std::size_t cells;
  CrossBoundary boundary = CrossBoundary::Pressure;

  // Контакт совмещён с узлом, масса каждой ячейки фиксируется при старте.
  CrossState initialState() const;
};
