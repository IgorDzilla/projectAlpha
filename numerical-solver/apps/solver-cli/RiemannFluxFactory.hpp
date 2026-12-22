#pragma once

#include "numerics/methods/fluxes/RiemannFlux.hpp"
#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"

#include <memory>
#include <string>
#include <string_view>

std::string availableRiemannFluxNames();
bool supportsRiemannFlux(std::string_view name);
std::unique_ptr<RiemannFlux> makeRiemannFlux(std::string_view name, double gamma,
                                             ExactRiemannOptions options = {});
