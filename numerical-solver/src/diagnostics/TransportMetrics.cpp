#include "numerics/diagnostics/TransportMetrics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace transport {
Error error(const Field<double, 1>& field, const Field<double, 1>& exact,
            double dx) {
  if (!field.isCompatibleWith(exact) || !std::isfinite(dx) || dx <= 0)
    throw std::invalid_argument("Invalid transport error inputs");
  Error result;
  for (std::size_t i = 0; i < field.size(); ++i) {
    const double e = std::abs(field[i] - exact[i]);
    result.l1 += dx * e;
    result.linf = std::max(result.linf, e);
  }
  if (!std::isfinite(result.l1))
    throw std::runtime_error("Non-finite transport error");
  return result;
}

History::History(double dx) : dx_(dx) {
  if (!std::isfinite(dx) || dx <= 0)
    throw std::invalid_argument("Invalid cell width");
}

void History::observe(const State<1>& state) {
  const auto& u = state.component(0);
  double tv = 0, mass = 0;
  for (std::size_t i = 0; i < u.size(); ++i) {
    tv += std::abs(u[(i + 1) % u.size()] - u[i]);
    mass += dx_ * u[i];
  }
  if (!std::isfinite(tv) || !std::isfinite(mass))
    throw std::runtime_error("Non-finite transport diagnostics");
  const auto step = samples_.size();
  const double growth = step ? tv - samples_.back().tv : 0;
  // Нулевой слой не участвует в максимуме. Все приращения могут быть
  // отрицательными.
  if (step == 1 || growth > maxGrowth()) maxStep_ = step;
  samples_.push_back({state.time(), tv, growth, mass});
}
}  // namespace transport
