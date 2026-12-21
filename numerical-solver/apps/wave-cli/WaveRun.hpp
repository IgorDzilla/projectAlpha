#pragma once

#include "toml-processor.hpp"

#include <cstddef>
#include <filesystem>

struct WaveRunResult {
  double finalTime;
  std::size_t steps;
  std::size_t snapshots;
};

/*
 * Собирает волновую задачу, проводит фиксированные шаги и пишет слои CSV.
 */
WaveRunResult runWave(const tomlprocessor::Config& config,
                      const std::filesystem::path& outputOverride = {});
