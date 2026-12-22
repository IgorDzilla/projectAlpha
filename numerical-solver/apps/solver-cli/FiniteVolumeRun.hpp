#pragma once

#include "config/EulerConfig.hpp"
#include "numerics/diagnostics/DensityMetrics.hpp"
#include "numerics/methods/reconstruction/EulerReconstruction.hpp"
#include <cstdint>
#include <optional>

struct FiniteVolumeRunResult {
  double finalTime;
  std::size_t replacements;
  std::optional<DensityMetrics> densityMetrics;
  double integrationSeconds = 0.0;
  std::size_t acceptedSteps = 0;
  std::uint64_t riemannSolves = 0;
  std::uint64_t physicalFluxEvaluations = 0;
  std::uint64_t expectedRiemannSolves = 0;
  std::optional<std::uint64_t> expectedPhysicalFluxEvaluations;
};

struct FiniteVolumeRunOptions {
  bool history = false;
  double slopeScale = 1.0;
  // Без значения берётся [solver] reconstruction_variables или умолчание схемы.
  std::optional<EulerReconstruction> reconstruction;
};

/*
 * Выполняет сеточный расчёт до конца интервала и считает метрики плотности.
 */
FiniteVolumeRunResult runFiniteVolume(const EulerConfig& config,
                                    FiniteVolumeRunOptions options = {});
