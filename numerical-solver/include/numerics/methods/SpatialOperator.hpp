#pragma once

#include "../core/State.hpp"

/* Вычисляет пространственную правую часть задачи для данного State.
 * Конкретная реализация связывает модель, схему и граничные условия.
 */
template <std::size_t Dim> class SpatialOperator {
public:
  virtual ~SpatialOperator() = default;

  // Уведомление после успешной проверки и принятия слоя, один раз за шаг.
  virtual void onStepAccepted(std::size_t) noexcept {}

  /*
   * Заполняет все производные, не меняя входной слой.
   */
  virtual void evaluate(const State<Dim> &state,
                        typename State<Dim>::Fields &rates) const = 0;

  /*
   * Заполняет правую часть с учётом фактического dt, если это нужно схеме.
   */
  virtual void evaluateForStep(const State<Dim>& state, double,
                               typename State<Dim>::Fields& rates) const {
    evaluate(state, rates);
  }

  /*
   * Возвращает предел dt для явного Эйлера; +inf означает отсутствие предела.
   */
  virtual double maxExplicitEulerStep(const State<Dim> &state) const = 0;

  /*
   * Проверяет физические условия; Solver отдельно проверяет структуру State.
   */
  virtual void validate(const State<Dim> &) const {}
};
