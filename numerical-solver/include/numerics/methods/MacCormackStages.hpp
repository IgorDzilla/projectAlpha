#pragma once

#include <cstddef>

namespace maccormack {
// Повторная попытка того же шага должна сохранить направление предиктора.
inline bool forward(bool alternate, std::size_t accepted) {
  return !alternate || accepted % 2 == 0;
}

// (23.4)–(23.5). На корректоре производные берутся по предсказанному слою.
inline double update(double old, double value, double dt, double dFdx, double dGdy, double source,
                     bool correct) {
  const double trial = value + dt * (source - dFdx - dGdy);
  return correct ? 0.5 * (old + trial) : trial;
}

// (23.7). x, y — обратные шаги. Для второй компоненты меняются скорости и множители.
template <class Field>
double viscous(const Field& w, const Field& other, std::size_t k, std::size_t n, double x, double y,
               double cx, double cy) {
  return cx * x * x * (w[k + 1] - 2 * w[k] + w[k - 1]) +
         cy * y * y * (w[k + n] - 2 * w[k] + w[k - n]) +
         x * y / 12 * (other[k + n + 1] - other[k + n - 1] - other[k - n + 1] + other[k - n - 1]);
}
}  // namespace maccormack
