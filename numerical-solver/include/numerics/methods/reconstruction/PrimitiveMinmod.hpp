#pragma once

#include "../../models/EulerEquations.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace reconstruction {
/* Возвращает ограниченный наклон по трём соседним значениям.
 * На экстремуме даёт ноль; при одинаковом знаке приращений берёт меньшее.
 */
inline double minmod(double prev, double cell, double next) {
  const double a = cell - prev, b = next - cell;
  if (a > 0 && b > 0) return std::min(a, b);
  if (a < 0 && b < 0) return std::max(a, b);
  return 0;
}

/*
 * Применяет minmod независимо к плотности, скорости и давлению.
 */
inline EulerPrimitiveState slope(const EulerPrimitiveState& prev,
    const EulerPrimitiveState& cell, const EulerPrimitiveState& next, double scale = 1.0) {
  return {scale * minmod(prev.density, cell.density, next.density),
          scale * minmod(prev.velocity, cell.velocity, next.velocity),
          scale * minmod(prev.pressure, cell.pressure, next.pressure)};
}

/* Восстанавливает состояние у края, сохраняя положительность rho и p.
 * При нарушении положительности возвращает центр и увеличивает счётчик.
 */
inline EulerPrimitiveState edge(const EulerPrimitiveState& center,
    const EulerPrimitiveState& delta, double weight, std::size_t& replacements) {
  EulerPrimitiveState w{center.density + weight * delta.density,
                        center.velocity + weight * delta.velocity,
                        center.pressure + weight * delta.pressure};
  if (!std::isfinite(w.density) || !std::isfinite(w.velocity) || !std::isfinite(w.pressure))
    throw std::runtime_error("non-finite reconstructed state");
  // Положительность важнее повышенного порядка: для этой грани возвращаем
  // исходное состояние ячейки и учитываем замену в диагностике.
  if (w.density <= 0 || w.pressure <= 0) {
    ++replacements;
    return center;
  }
  return w;
}
}
