#pragma once

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>

#include "../integrators/TimeIntegrator.hpp"
#include "Solver.hpp"

/* Ведёт полный расчёт во времени с явным интегратором.
 * spatial_ содержит формулы задачи, integrator_ — формулу одного шага;
 * этот класс выбирает dt и принимает только проверенные состояния.
 */
template <std::size_t Dim>
class ExplicitSolver final : public Solver<Dim> {
  State<Dim> state_;
  std::unique_ptr<SpatialOperator<Dim>> spatial_;
  std::unique_ptr<TimeIntegrator<Dim>> integrator_;
  double stepLimit_;
  std::size_t acceptedSteps_ = 0;

  /*
   * Проверяет общую структуру State и физические ограничения оператора.
   */
  void validate(const State<Dim> &state) const {
    state.validate();
    spatial_->validate(state);
  }

  /*
   * Рассчитывает кандидата нового слоя и принимает его после всех проверок.
   */
  void advance(double dt, double nextTime) {
    if (!std::isfinite(nextTime) || nextTime <= state_.time())
      throw std::runtime_error("Time step does not advance finite time");
    // Считаем новый слой в копии: если интегратор или проверка физики выбросит
    // исключение, последний принятый слой state_ останется целым.
    auto candidate = state_;
    candidate.replaceFields(integrator_->advance(state_, *spatial_, dt));
    candidate.setTime(nextTime);
    validate(candidate);
    // До этой строки исходные поля и время остаются неизменными.
    state_ = std::move(candidate);
    // Учитываем шаг после принятия нового состояния. Неудачный шаг сюда не попадёт.
    ++acceptedSteps_;
    spatial_->onStepAccepted(acceptedSteps_);
  }

 public:
  using Observer = typename Solver<Dim>::Observer;

  /*
   * Получает начальный слой и владение оператором с интегратором.
   */
  ExplicitSolver(State<Dim> initial,
                 std::unique_ptr<SpatialOperator<Dim>> spatial,
                 std::unique_ptr<TimeIntegrator<Dim>> integrator,
                 double stepLimit)
      : state_(std::move(initial)),
        spatial_(std::move(spatial)),
        integrator_(std::move(integrator)),
        stepLimit_(stepLimit) {
    if (!spatial_ || !integrator_)
      throw std::invalid_argument(
          "Solver requires a spatial operator and integrator");
    if (!std::isfinite(stepLimit_) || stepLimit_ <= 0.0)
      throw std::invalid_argument(
          "Solver step limit must be positive and finite");
    validate(state_);
  }

  /*
   * Возвращает последний принятый слой расчёта.
   */
  const State<Dim> &state() const noexcept override { return state_; }
  std::size_t acceptedSteps() const noexcept { return acceptedSteps_; }

  /*
   * Совмещает ограничение интегратора с пользовательским stepLimit_.
   */
  double maxTimeStep() const override {
    validate(state_);
    // Например, для ExplicitEuler + FiniteVolume это переход к CFL-оценке
    // FiniteVolume::maxExplicitEulerStep().
    const double limit = integrator_->maxTimeStep(state_, *spatial_);
    if (std::isnan(limit) || limit <= 0.0)
      throw std::runtime_error("Invalid integrator step limit");
    return std::min(stepLimit_, limit);
  }

  /*
   * Выполняет один допустимый шаг, сохраняя прежний слой при ошибке.
   */
  void step(double dt) override {
    if (!std::isfinite(dt) || dt <= 0.0 || dt > maxTimeStep())
      throw std::invalid_argument(
          "Requested time step exceeds the allowed limit");
    advance(dt, state_.time() + dt);
  }

  /*
   * Повторяет шаги до endTime, выводя начальный и выбранные принятые слои.
   */
  void run(double endTime, const Observer &observer = {},
           const RunOptions &options = {}) override {
    if (!std::isfinite(endTime) || endTime < state_.time())
      throw std::invalid_argument(
          "End time must be finite and not precede current time");
    if (options.saveEvery == 0 || options.maxSteps == 0)
      throw std::invalid_argument(
          "Output interval and step budget must be positive");
    // Наблюдатель получает уже принятый State; приложение использует его
    // для CSV. Начальный слой тоже относится к результату расчёта.
    if (observer) observer(state_);

    const double startTime = state_.time();
    double fixedDt = 0;
    std::size_t steps = 0;
    while (state_.time() < endTime) {
      if (steps == options.maxSteps)
        throw std::runtime_error("Maximum number of time steps reached");
      const double remaining = endTime - state_.time();
      if (!std::isfinite(remaining))
        throw std::invalid_argument("Time interval cannot be represented");
      // Последний шаг укорачивается, чтобы завершить ровно в endTime.
      const double limit = maxTimeStep();
      if (steps == 0) fixedDt = limit;
      const double dt = std::min(options.fixedStep ? fixedDt : limit, remaining);
      if (dt > limit)
        throw std::runtime_error("Fixed time step exceeds the current limit");
      double nextTime = dt == remaining ? endTime : state_.time() + dt;
      if (options.fixedStep && dt < remaining) {
        // Отсчёт от начала исключает накопление ошибки и лишний шаг
        // Лакса — Фридрихса с ненулевой диффузией даже при dt → 0.
        nextTime = std::fma(static_cast<double>(steps + 1), fixedDt, startTime);
        if (std::nextafter(nextTime, endTime) >= endTime) nextTime = endTime;
      }
      advance(dt, nextTime);
      ++steps;
      if (observer &&
          (steps % options.saveEvery == 0 || state_.time() == endTime))
        observer(state_);
    }
  }
};
