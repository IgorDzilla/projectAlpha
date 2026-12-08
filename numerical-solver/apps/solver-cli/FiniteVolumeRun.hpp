#pragma once

#include "config/EulerConfig.hpp"
#include "numerics/diagnostics/DensityMetrics.hpp"

struct FiniteVolumeRunResult {
  double finalTime;
  std::size_t replacements;
  std::optional<DensityMetrics> densityMetrics;
};

FiniteVolumeRunResult runFiniteVolume(const EulerConfig& config);
