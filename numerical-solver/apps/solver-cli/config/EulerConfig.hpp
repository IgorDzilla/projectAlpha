#pragma once

#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"
#include "toml.hpp"

#include <filesystem>
#include <optional>
#include <vector>
#include <string>

struct EulerOutputConfig {
  std::filesystem::path directory;
  std::vector<std::string> fields{"density", "momentum", "energy", "velocity", "pressure"};
};

struct EulerGridConfig {
  std::size_t cells;
  double cfl;
  std::string scheme;
  std::string boundary;
  std::string flux = "exact";
};
struct EulerConfig {
  double gamma = 1.4;
  double xMin = 0.0, xMax = 1.0, tStart = 0.0, tEnd = 0.0;
  std::size_t points = 0; // Число точек отбора профиля.
  bool entropyWave = false;
  double discontinuity = 0.5;
  EulerPrimitiveState left, right;
  ExactRiemannOptions exact;
  std::optional<EulerGridConfig> grid; // TOML v4: расчёт средних по ячейкам.
  std::optional<EulerOutputConfig> output;
};

EulerConfig parseEulerConfig(const toml::table& table,
                             const std::filesystem::path& baseDirectory = ".");
EulerConfig readEulerConfig(const std::filesystem::path& path);
