#pragma once

#include "PrimitiveMinmod.hpp"
#include <array>

/// Переменные, в которых ограничиваются наклоны внутри ячейки.
enum class EulerReconstruction { Primitive, Conservative, Characteristic };

inline const char* reconstructionName(EulerReconstruction variables) {
  switch (variables) {
    case EulerReconstruction::Primitive: return "primitive";
    case EulerReconstruction::Conservative: return "conservative";
    case EulerReconstruction::Characteristic: return "characteristic";
  }
  throw std::invalid_argument("Unknown reconstruction variables");
}

/// Реконструкция состояний на гранях одномерной сетки Эйлера.
namespace reconstruction {
using Increment = std::array<double, 3>;

/// Проецирует скачок from → to на три волны в базисе center со скоростью звука a.
inline Increment characteristicJump(const EulerPrimitiveState& from,
    const EulerPrimitiveState& to, const EulerPrimitiveState& center, double a) {
  const double density = to.density - from.density;
  const double velocity = to.velocity - from.velocity;
  const double pressure = to.pressure - from.pressure;
  return {0.5 * (pressure - center.density * a * velocity),
          density - pressure / (a * a),
          0.5 * (pressure + center.density * a * velocity)};
}

/// Вычисляет minmod по трём соседям и умножает наклон на scale. Для характеристик возвращает приращение в примитивных переменных.
inline Increment limitedIncrement(const EulerPrimitiveState& prev,
    const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
    const EulerEquations& gas, EulerReconstruction variables, double scale) {
  if (variables == EulerReconstruction::Primitive) {
    const auto delta = slope(prev, cell, next, scale);
    return {delta.density, delta.velocity, delta.pressure};
  }
  if (variables == EulerReconstruction::Conservative) {
    const auto p = gas.toConservative(prev);
    const auto c = gas.toConservative(cell);
    const auto n = gas.toConservative(next);
    return {scale * minmod(p.density, c.density, n.density),
            scale * minmod(p.momentum, c.momentum, n.momentum),
            scale * minmod(p.energy, c.energy, n.energy)};
  }
  const double a = gas.soundSpeed(cell);
  const auto left = characteristicJump(prev, cell, cell, a);
  const auto right = characteristicJump(cell, next, cell, a);
  Increment amplitudes;
  for (std::size_t k = 0; k < amplitudes.size(); ++k)
    amplitudes[k] = scale * minmod(-left[k], 0, right[k]);
  return {amplitudes[1] + (amplitudes[0] + amplitudes[2]) / (a * a),
          (amplitudes[2] - amplitudes[0]) / (cell.density * a),
          amplitudes[0] + amplitudes[2]};
}

/// Восстанавливает край с весом ±0.5. При неположительном состоянии возвращает центр и увеличивает replacements.
inline EulerPrimitiveState reconstructedEdge(const EulerPrimitiveState& center,
    const Increment& delta, double weight, const EulerEquations& gas,
    EulerReconstruction variables, std::size_t& replacements) {
  if (variables != EulerReconstruction::Conservative)
    return edge(center, {delta[0], delta[1], delta[2]}, weight, replacements);
  auto q = gas.toConservative(center);
  q.density += weight * delta[0];
  q.momentum += weight * delta[1];
  q.energy += weight * delta[2];
  if (!std::isfinite(q.density) || !std::isfinite(q.momentum) || !std::isfinite(q.energy))
    throw std::runtime_error("non-finite reconstructed conservative state");
  if (q.density <= 0) {
    ++replacements;
    return center;
  }
  const double pressure = (gas.gamma() - 1) *
                         (q.energy - 0.5 * q.momentum * (q.momentum / q.density));
  if (!std::isfinite(pressure))
    throw std::runtime_error("non-finite reconstructed pressure");
  if (pressure <= 0) {
    ++replacements;
    return center;
  }
  return gas.toPrimitive(q);
}
}
