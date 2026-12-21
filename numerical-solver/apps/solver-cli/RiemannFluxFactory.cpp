#include "RiemannFluxFactory.hpp"

#include "numerics/methods/fluxes/GodunovFlux.hpp"
#include "numerics/methods/riemann/HllcRiemannSolver.hpp"
#include "numerics/methods/riemann/RoeRiemannSolver.hpp"

#include <stdexcept>
#include <string>

namespace {
using FluxPtr = std::unique_ptr<RiemannFlux>;
using Builder = FluxPtr (*)(double, ExactRiemannOptions);

// Парсер и запуск используют один набор имён. Выбор делается один раз до цикла по времени.
Builder findBuilder(std::string_view name) {
  if (name == "exact")
    return [](double gamma, ExactRiemannOptions options) -> FluxPtr {
      return std::make_unique<GodunovFlux>(gamma, options);
    };
  if (name == "roe")
    return [](double gamma, ExactRiemannOptions) -> FluxPtr {
      return std::make_unique<RoeRiemannSolver>(gamma);
    };
  if (name == "hllc")
    return [](double gamma, ExactRiemannOptions) -> FluxPtr {
      return std::make_unique<HllcRiemannSolver>(gamma);
    };
  if (name == "roe_nofix")
    return [](double gamma, ExactRiemannOptions) -> FluxPtr {
      return std::make_unique<RoeRiemannSolver>(gamma, false);
    };
  return nullptr;
}
}

bool supportsRiemannFlux(std::string_view name) {
  return findBuilder(name) != nullptr;
}

// CHECK: RIEMANN_FACTORY
std::unique_ptr<RiemannFlux> makeRiemannFlux(std::string_view name, double gamma,
                                             ExactRiemannOptions options) {
  const auto build = findBuilder(name);
  if (!build)
    throw std::invalid_argument("Unsupported solver.flux: " + std::string(name));
  return build(gamma, options);
}
