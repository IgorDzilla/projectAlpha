#pragma once

#include "../core/State.hpp"

#include <cstddef>
#include <functional>

struct RunOptions {
  std::size_t saveEvery = 1;
  std::size_t maxSteps = 1000000;
  bool fixedStep = false;  // Равномерная сетка времени до последнего шага.
};

/** Управляет полным расчётом во времени через общий интерфейс.
 * Пространственные формулы и конкретный интегратор задаёт реализация.
 */
template <std::size_t Dim> class Solver {
public:
  using Observer = std::function<void(const State<Dim> &)>;

  virtual ~Solver() = default;
  /**
   * Возвращает последний принятый слой расчёта.
   */
  virtual const State<Dim> &state() const noexcept = 0;
  /**
   * Возвращает допустимый шаг для текущего состояния.
   */
  virtual double maxTimeStep() const = 0;
  /**
   * Пробует один шаг dt и сохраняет состояние только при успехе.
   */
  virtual void step(double dt) = 0;
  /**
   * Выполняет шаги до endTime и сообщает наблюдателю сохранённые слои.
   */
  virtual void run(double endTime, const Observer &observer = {},
                   const RunOptions &options = {}) = 0;
};
