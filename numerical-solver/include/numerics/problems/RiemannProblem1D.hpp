#pragma once

#include "../models/EulerState.hpp"

/*
 * Задаёт два постоянных состояния по сторонам исходного разрыва x0.
 */
class RiemannProblem1D {
 public:
  /*
   * Сохраняет оба состояния в консервативных переменных.
   */
  RiemannProblem1D(EulerPrimitiveState left, EulerPrimitiveState right,
                   double discontinuity, double gamma = 1.4);
  /*
   * Строит начальные средние U по всем ячейкам сетки.
   */
  State<1> initialState(const CartesianMesh<1>& mesh, double time = 0.0) const;
  State<1> initialState(const CartesianMesh<1>&&, double = 0.0) const = delete;

 private:
  EulerEquations gas_;
  EulerConservativeState left_, right_;
  double x0_;
};
