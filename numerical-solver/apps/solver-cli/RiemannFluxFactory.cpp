#include "RiemannFluxFactory.hpp"

#include "numerics/methods/fluxes/GodunovFlux.hpp"
#include "numerics/methods/riemann/HllRiemannSolver.hpp"
#include "numerics/methods/riemann/HllcRiemannSolver.hpp"
#include "numerics/methods/riemann/OsherRiemannSolver.hpp"
#include "numerics/methods/riemann/RoeRiemannSolver.hpp"

#include <stdexcept>
#include <string>

namespace {
using FluxPtr = std::unique_ptr<RiemannFlux>;
using Builder = FluxPtr (*)(double, ExactRiemannOptions);

// Имена для TOML и функции создания берутся из одного списка.
struct FluxEntry {
  std::string_view name;
  Builder build;
};
const FluxEntry fluxes[] = {
    {"exact", [](double gamma, ExactRiemannOptions options) -> FluxPtr {
       return std::make_unique<GodunovFlux>(gamma, options);
     }},
    {"roe", [](double gamma, ExactRiemannOptions) -> FluxPtr {
       return std::make_unique<RoeRiemannSolver>(gamma);
     }},
    {"roe_nofix", [](double gamma, ExactRiemannOptions) -> FluxPtr {
       return std::make_unique<RoeRiemannSolver>(gamma, false);
     }},
    {"osher", [](double gamma, ExactRiemannOptions) -> FluxPtr {
       return std::make_unique<OsherRiemannSolver>(gamma);
     }},
    {"hll", [](double gamma, ExactRiemannOptions) -> FluxPtr {
       return std::make_unique<HllRiemannSolver>(gamma);
     }},
    {"hllc", [](double gamma, ExactRiemannOptions) -> FluxPtr {
       return std::make_unique<HllcRiemannSolver>(gamma);
     }},
};

Builder findBuilder(std::string_view name) {
  for (const auto& entry : fluxes)
    if (entry.name == name) return entry.build;
  return nullptr;
}
}

std::string availableRiemannFluxNames() {
  std::string names;
  for (const auto& entry : fluxes) {
    if (!names.empty()) names += ", ";
    names += entry.name;
  }
  return names;
}

bool supportsRiemannFlux(std::string_view name) {
  return findBuilder(name) != nullptr;
}

// CHECK: RIEMANN_FACTORY
std::unique_ptr<RiemannFlux> makeRiemannFlux(std::string_view name, double gamma,
                                             ExactRiemannOptions options) {
  const auto build = findBuilder(name);
  if (!build)
    throw std::invalid_argument("Unsupported solver.flux: " + std::string(name)
                                + "; available: " + availableRiemannFluxNames());
  return build(gamma, options);
}
