#include "TransportConfig.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "toml.hpp"

namespace {
void checkKeys(const toml::table& table,
               std::initializer_list<std::string_view> allowed) {
  for (const auto& [key, value] : table) {
    (void)value;
    if (std::find(allowed.begin(), allowed.end(), key.str()) == allowed.end())
      throw std::invalid_argument("Unknown field: " + std::string(key.str()));
  }
}

const toml::table& section(const toml::table& root, const char* key,
                           std::initializer_list<std::string_view> allowed) {
  const auto* part = root[key].as_table();
  if (!part) throw std::invalid_argument(std::string("Expected table: ") + key);
  checkKeys(*part, allowed);
  return *part;
}

double number(toml::node_view<const toml::node> node, const char* name) {
  const auto value = node.value<double>();
  if (!node.is_number() || !value || !std::isfinite(*value))
    throw std::invalid_argument(std::string("Expected finite number: ") + name);
  return *value;
}

std::pair<double, double> interval(const toml::table& domain, const char* key) {
  auto range = domain[key];
  if (!range.is_array() || range.as_array()->size() != 2)
    throw std::invalid_argument(std::string("Expected pair: ") + key);
  return {number(range[0], key), number(range[1], key)};
}
}  // namespace

TransportConfig readTransportConfig(const std::filesystem::path& path) {
  const auto root = toml::parse_file(path.string());
  checkKeys(root, {"config_version", "problem", "parameters", "domain", "grid",
                   "initials", "boundaries", "solver", "output"});
  if (root["config_version"].value_exact<std::int64_t>() != 1 ||
      section(root, "problem", {"type"})["type"] != "linear_transport_1d")
    throw std::invalid_argument(
        "Expected linear_transport_1d config_version 1");
  if (section(root, "boundaries", {"type"})["type"] != "periodic")
    throw std::invalid_argument("Expected periodic boundaries");
  const auto& domain = section(root, "domain", {"x", "t"});
  const auto [left, right] = interval(domain, "x");
  const auto [start, end] = interval(domain, "t");
  if (left != 0 || right != 1 || end < start || !std::isfinite(end - start))
    throw std::invalid_argument("Expected x=[0,1] and t_end >= t_start");
  TransportConfig config{};
  config.start = start;
  config.end = end;
  config.profile = section(root, "initials", {"type"})["type"].value_or("");
  if (config.profile != "sine" && config.profile != "composite")
    throw std::invalid_argument("Expected sine or composite");
  config.speed =
      number(section(root, "parameters", {"speed"})["speed"], "speed");
  const auto& solver = section(root, "solver", {"scheme", "limiter", "cfl"});
  config.cfl = number(solver["cfl"], "cfl");
  if (config.speed <= 0 || config.cfl <= 0 || config.cfl > 1)
    throw std::invalid_argument("Expected speed > 0 and CFL in (0,1]");
  const std::map<std::string, TransportScheme> schemes{
      {"upwind", TransportScheme::Upwind},
      {"lax_friedrichs", TransportScheme::LaxFriedrichs},
      {"lax_wendroff", TransportScheme::LaxWendroff},
      {"beam_warming", TransportScheme::BeamWarming},
      {"tvd", TransportScheme::TVD}};
  config.schemeName = solver["scheme"].value_or("");
  if (!schemes.count(config.schemeName))
    throw std::invalid_argument("Unknown solver.scheme");
  config.scheme = schemes.at(config.schemeName);
  if (config.scheme == TransportScheme::TVD) {
    const std::map<std::string, TVDLimiter> limiters{
        {"minmod", TVDLimiter::Minmod},
        {"vanleer", TVDLimiter::VanLeer},
        {"superbee", TVDLimiter::Superbee},
        {"mc", TVDLimiter::MC}};
    const std::string name = solver["limiter"].value_or("");
    if (!limiters.count(name))
      throw std::invalid_argument("Expected a known TVD limiter");
    config.limiter = limiters.at(name);
    config.schemeName += "_" + name;
  } else if (solver.contains("limiter"))
    throw std::invalid_argument("Limiter requires TVD scheme");
  const auto cells =
      section(root, "grid", {"cells"})["cells"].value_exact<std::int64_t>();
  if (!cells || *cells < (config.scheme == TransportScheme::Upwind ? 2 : 3) ||
      static_cast<std::uint64_t>(*cells) >=
          std::numeric_limits<std::size_t>::max())
    throw std::invalid_argument("Invalid grid.cells");
  config.cells = static_cast<std::size_t>(*cells);
  if (root.contains("output")) {
    const std::string dir =
        section(root, "output", {"directory"})["directory"].value_or("");
    if (dir.empty()) throw std::invalid_argument("Expected output.directory");
    config.output = path.parent_path() / dir;
  }
  return config;
}
