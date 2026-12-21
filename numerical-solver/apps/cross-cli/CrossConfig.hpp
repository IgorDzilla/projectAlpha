#pragma once

#include "numerics/integrators/CrossStepper.hpp"

#include <filesystem>
#include <string>

struct CrossConfig {
  CrossProblem1D problem;
  CrossOptions options;
  double endTime;
  std::filesystem::path output;
};

CrossConfig readCrossConfig(const std::filesystem::path& path);
std::string energyName(CrossEnergy form);
