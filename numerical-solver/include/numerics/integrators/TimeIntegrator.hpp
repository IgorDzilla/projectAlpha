#pragma once

#include "../methods/SpatialOperator.hpp"

/*
 * Задаёт временной шаг независимо от конкретной пространственной задачи.
 */
template <std::size_t Dim> class TimeIntegrator {
public:
  virtual ~TimeIntegrator() = default;

  /*
   * Запрашивает ограничение dt у пространственного оператора.
   */
  virtual double maxTimeStep(const State<Dim> &state,
                             const SpatialOperator<Dim> &spatial) const = 0;

  /*
   * Возвращает новые поля, не меняя вход; время позже принимает Solver.
   */
  virtual typename State<Dim>::Fields advance(
      const State<Dim> &state, const SpatialOperator<Dim> &spatial,
      double dt) const = 0;
};
