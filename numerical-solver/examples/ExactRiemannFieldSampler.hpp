#pragma once

#include "numerics/core/State.hpp"
#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"

#include <cmath>
#include <stdexcept>

/* Выбирает точное решение на координатах сетки без временных шагов.
 * Возвращаемый State содержит узловые или центральные примитивные поля.
 */
class ExactRiemannFieldSampler {
 public:
  /*
   * Решает начальный разрыв один раз и сохраняет результат для выборки.
   */
  ExactRiemannFieldSampler(EulerPrimitiveState left, EulerPrimitiveState right,
                           double gamma, double discontinuity,
                           double initialTime = 0.0,
                           ExactRiemannOptions options = {})
      : x0_(finite(discontinuity, "Discontinuity")),
        initialTime_(finite(initialTime, "Initial time")),
        solver_(gamma, options),
        solution_(solver_.solve(left, right)) {}

  /*
   * Возвращает сохранённые параметры волн и звёздных состояний.
   */
  const RiemannSolution& solution() const noexcept { return solution_; }

  /*
   * Возвращает точечные rho, u, p в центрах ячеек или узлах.
   */
  State<1> sample(const Mesh<1>& mesh, double time,
                  FieldLocation location = FieldLocation::CellCenter) const {
    if (!std::isfinite(time) || time < initialTime_ ||
        !std::isfinite(time - initialTime_))
      throw std::invalid_argument("Sample time must be finite and not precede the initial time");
    if (location != FieldLocation::CellCenter && location != FieldLocation::Node)
      throw std::invalid_argument("Exact point samples require CellCenter or Node location");

    State<1> profile(mesh, {"density", "velocity", "pressure"}, time, location);
    Field<double, 1>& density = profile.component(0);
    Field<double, 1>& velocity = profile.component(1);
    Field<double, 1>& pressure = profile.component(2);
    const double elapsed = time - initialTime_;

    for (std::size_t i = 0; i < density.size(); ++i) {
      const double x = location == FieldLocation::Node
          ? mesh.nodePosition(i)[0] : mesh.cellCenter(i)[0];
      if (!std::isfinite(x))
        throw std::invalid_argument("Mesh sample coordinate must be finite");
      const EulerPrimitiveState value = elapsed == 0.0
          ? (x < x0_ ? solution_.left : solution_.right)
          : solver_.sample(solution_, (x - x0_) / elapsed);
      density[i] = value.density;
      velocity[i] = value.velocity;
      pressure[i] = value.pressure;
    }
    profile.validate();
    return profile;
  }

  State<1> sample(const Mesh<1>&&, double,
                  FieldLocation = FieldLocation::CellCenter) const = delete;

 private:
  /*
   * Проверяет конечность координаты разрыва или начального времени.
   */
  static double finite(double value, const char* name) {
    if (!std::isfinite(value)) throw std::invalid_argument(name);
    return value;
  }

  double x0_;
  double initialTime_;
  ExactEulerRiemannSolver solver_;
  RiemannSolution solution_;
};
