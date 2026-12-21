#pragma once

#include <cstddef>
#include <vector>

namespace transport {
/* Шаг Мак-Кормака (23.11) для скалярного закона u_t + f(u)_x = 0 с периодическими границами.
 * Возвращает (u^{n+1} - u^n)/dt через поток (23.16) ½[f(u_{i+1}) + f(u*_i)];
 * при forward = false предиктор берёт разность назад, корректор — вперёд.
 */
template <class Flux>
std::vector<double> macCormackRates(const std::vector<double>& u, Flux f, double dt, double dx,
                                    bool forward) {
  const auto n = u.size();
  const auto next = [n](std::size_t i) { return i + 1 == n ? 0 : i + 1; };
  const auto prev = [n](std::size_t i) { return i == 0 ? n - 1 : i - 1; };
  const double r = dt / dx;
  std::vector<double> flux(n), star(n), face(n), rates(n);
  for (std::size_t i = 0; i < n; ++i) flux[i] = f(u[i]);
  for (std::size_t i = 0; i < n; ++i)
    star[i] = forward ? u[i] - r * (flux[next(i)] - flux[i]) : u[i] - r * (flux[i] - flux[prev(i)]);
  // face[i] — поток на грани i+1/2.
  for (std::size_t i = 0; i < n; ++i)
    face[i] = forward ? 0.5 * (flux[next(i)] + f(star[i])) : 0.5 * (flux[i] + f(star[next(i)]));
  for (std::size_t i = 0; i < n; ++i) rates[i] = (face[prev(i)] - face[i]) / dx;
  return rates;
}
}  // namespace transport
