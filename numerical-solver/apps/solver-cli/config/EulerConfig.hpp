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
  // Предельная реконструкция схемы semenov: начальные приращения и способ наклона.
  std::string start = "minmod";
  std::string limit = "sequential";
  bool predictor = true;
  // Интегратор по времени: euler или rk3 (по умолчанию rk3 для eno3 и weno5).
  std::string time = "euler";
  // [solver] reconstruction_variables; без значения действует умолчание схемы.
  std::optional<std::string> reconstruction = std::nullopt;
  // Поправка положительности (22.7) для eno3 и weno5.
  bool positivity = true;
  // Схема maccormack: коэффициент вязкости (23.17) и чередование направлений разностей.
  double kappa = 1.0;
  bool alternate = false;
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

/* Проверяет уже разобранную таблицу TOML и возвращает параметры расчёта.
 * baseDirectory служит основой для относительного output.directory.
 */
EulerConfig parseEulerConfig(const toml::table& table,
                             const std::filesystem::path& baseDirectory = ".");
/*
 * Читает файл TOML и разрешает пути относительно каталога файла.
 */
EulerConfig readEulerConfig(const std::filesystem::path& path);
