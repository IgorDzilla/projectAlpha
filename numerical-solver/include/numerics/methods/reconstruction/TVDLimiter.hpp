#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

enum class TVDLimiter { Minmod, VanLeer, Superbee, MC };

namespace transport {
// Возвращаем сразу φ(Δup/Δ)·Δ. Масштабирование исключает деление на
// нулевой или очень малый скачок и сохраняет знак убывающего профиля.
// CHECK: TVD_LIMITER
inline double limitedJump(double up, double jump, TVDLimiter limiter) {
  if (jump == 0 || up == 0 || std::signbit(up) != std::signbit(jump)) return 0;
  const double a = std::abs(up), b = std::abs(jump);
  const double lo = std::min(a, b), hi = std::max(a, b);
  double magnitude;
  switch (limiter) {
    case TVDLimiter::Minmod:
      magnitude = lo;
      break;
    case TVDLimiter::VanLeer:
      magnitude = lo / (0.5 + 0.5 * (lo / hi));
      break;
    case TVDLimiter::Superbee:
      magnitude = std::min(2 * lo, hi);
      break;
    case TVDLimiter::MC:
      magnitude = std::min(2 * lo, 0.5 * a + 0.5 * b);
      break;
    default:
      throw std::invalid_argument("Unknown TVD limiter");
  }
  return std::copysign(magnitude, jump);
}
}  // namespace transport
