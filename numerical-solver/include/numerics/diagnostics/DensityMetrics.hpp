#pragma once

#include "../core/Field.hpp"
#include "../methods/riemann/ExactEulerRiemannSolver.hpp"

// Плотность точного решения одного разрыва, усреднённая по физическим ячейкам.
Field<double,1> riemannDensityAverages(const CartesianMesh<1>& mesh,
    const ExactEulerRiemannSolver& exact, const EulerPrimitiveState& left,
    const EulerPrimitiveState& right, double x0, double elapsed);

struct DensityMetrics {
  double epsilonN;
  double tvNumerical;
  double tvExact;
  double linf;
  double tvPlus() const { return tvNumerical - tvExact; }
};

// Норма и вариация по пп. 1.6–1.7 на одной равномерной сетке.
DensityMetrics compareDensity(const Field<double,1>& numerical, const Field<double,1>& reference);
