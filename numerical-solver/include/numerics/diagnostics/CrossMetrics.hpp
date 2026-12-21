#pragma once

#include "numerics/core/Mesh.hpp"
#include "numerics/integrators/CrossStepper.hpp"

struct CrossBalance {
  double mass = 0, momentum = 0, internal = 0, kinetic = 0;
  double minV, minRho, minP;
  double energy() const { return internal + kinetic; }
};

CrossBalance crossBalance(const CrossState& state, const CrossStepper& stepper);

struct CrossSample {
  double rho, u, p;
};

// Средняя плотность по пересечению интервалов, u и p в центре.
// За свободным краем продолжаем исходное внешнее состояние.
std::vector<CrossSample> crossProfile(const CrossState& state, const CrossStepper& stepper,
                                      const CrossProblem1D& problem, const CartesianMesh<1>& mesh);
