#pragma once

#include "Field.hpp"

#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>

// Заданные значения смещения в крайних узлах одномерной сетки.
class DirichletBoundary1D {
public:
  using Value = std::function<double(double)>;

  /*
   * Сохраняет функции заданного смещения на левой и правой границе.
   */
  DirichletBoundary1D(Value left, Value right)
      : left_(std::move(left)), right_(std::move(right)) {
    if (!left_ || !right_)
      throw std::invalid_argument("Both Dirichlet boundary functions are required");
  }

  /*
   * Записывает значения граничных узлов в заданный момент времени.
   */
  void apply(Field<double, 1>& position, double time) const {
    if (position.location() != FieldLocation::Node || position.size() < 2)
      throw std::invalid_argument("Dirichlet boundary requires a nodal field");
    const double left = left_(time);
    const double right = right_(time);
    if (!std::isfinite(left) || !std::isfinite(right))
      throw std::runtime_error("Non-finite Dirichlet boundary value");
    position[0] = left;
    position[position.size() - 1] = right;
  }

private:
  Value left_;
  Value right_;
};
