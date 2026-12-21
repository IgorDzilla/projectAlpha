#pragma once

#include "../core/Field.hpp"
#include "../methods/riemann/ExactEulerRiemannSolver.hpp"

/*
 * Вычисляет точные средние плотности по физическим ячейкам сетки.
 */
Field<double,1> riemannDensityAverages(const CartesianMesh<1>& mesh,
    const ExactEulerRiemannSolver& exact, const EulerPrimitiveState& left,
    const EulerPrimitiveState& right, double x0, double elapsed);

struct DensityMetrics {
  double epsilonN;
  double tvNumerical;
  double tvExact;
  double linf;
  /*
   * Возвращает избыток полной вариации численного профиля над точным.
   */
  double tvPlus() const { return tvNumerical - tvExact; }
};

/*
 * Сравнивает численную и точную плотность на одной равномерной сетке.
 */
DensityMetrics compareDensity(const Field<double,1>& numerical, const Field<double,1>& reference);
