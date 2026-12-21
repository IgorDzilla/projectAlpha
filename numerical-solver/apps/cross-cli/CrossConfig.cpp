#include "CrossConfig.hpp"

#include "toml.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace {
void checkKeys(const toml::table& t, std::initializer_list<std::string_view> keys) {
  for (const auto& [key, value] : t) {
    (void)value;
    if (std::find(keys.begin(), keys.end(), key.str()) == keys.end())
      throw std::invalid_argument("Unknown field: " + std::string(key.str()));
  }
}

const toml::table& section(const toml::table& t, const char* key) {
  const auto* table = t[key].as_table();
  if (!table)
    throw std::invalid_argument(std::string("Expected table: ") + key);
  return *table;
}

double number(const toml::table& t, const char* key) {
  const auto value = t[key].value<double>();
  if (!t[key].is_number() || !value || !std::isfinite(*value))
    throw std::invalid_argument(std::string("Expected finite number: ") + key);
  return *value;
}

EulerPrimitiveState primitive(const toml::table& t) {
  checkKeys(t, {"density", "velocity", "pressure"});
  return {number(t, "density"), number(t, "velocity"), number(t, "pressure")};
}
} // namespace

std::string energyName(CrossEnergy form) {
  if (form == CrossEnergy::Internal)
    return "internal";
  if (form == CrossEnergy::Total)
    return "total";
  return "weighted";
}

CrossConfig readCrossConfig(const std::filesystem::path& path) {
  const auto root = toml::parse_file(path.string());
  checkKeys(root, {"problem", "grid", "initials", "solver", "output"});
  const auto& problem = section(root, "problem");
  const auto& grid = section(root, "grid");
  const auto& initial = section(root, "initials");
  const auto& solver = section(root, "solver");
  const auto& output = section(root, "output");
  checkKeys(problem, {"gamma", "t_end", "boundary"});
  checkKeys(grid, {"cells", "x_min", "x_max"});
  checkKeys(initial, {"left", "right", "discontinuity"});
  checkKeys(solver, {"energy_form", "cfl", "nu1", "nu2"});
  checkKeys(output, {"directory"});

  const auto cells = grid["cells"].value_exact<std::int64_t>();
  if (!cells || *cells < 2 ||
      static_cast<std::uint64_t>(*cells) >= std::numeric_limits<std::size_t>::max())
    throw std::invalid_argument("Invalid grid.cells");
  const auto boundary = problem["boundary"].value<std::string>();
  if (boundary != "pressure" && boundary != "wall")
    throw std::invalid_argument("Expected pressure or wall boundary");
  CrossProblem1D p{EulerEquations(number(problem, "gamma")),
                   primitive(section(initial, "left")),
                   primitive(section(initial, "right")),
                   number(grid, "x_min"),
                   number(grid, "x_max"),
                   number(initial, "discontinuity"),
                   static_cast<std::size_t>(*cells),
                   boundary == "wall" ? CrossBoundary::Wall : CrossBoundary::Pressure};
  const auto form = solver["energy_form"].value<std::string>();
  CrossOptions options;
  if (form == "internal")
    options.energy = CrossEnergy::Internal;
  else if (form == "total")
    options.energy = CrossEnergy::Total;
  else if (form == "weighted")
    options.energy = CrossEnergy::Weighted;
  else
    throw std::invalid_argument("Unknown solver.energy_form");
  options.cfl = number(solver, "cfl");
  options.nu1 = number(solver, "nu1");
  options.nu2 = number(solver, "nu2");
  const double end = number(problem, "t_end");
  if (!(end > 0))
    throw std::invalid_argument("Expected positive t_end");
  const auto dir = output["directory"].value<std::string>();
  if (!dir || dir->empty() || dir->find('\0') != std::string::npos)
    throw std::invalid_argument("Expected output.directory");
  return {p, options, end, path.parent_path() / *dir};
}
