#include "EulerConfig.hpp"
#include "RiemannFluxFactory.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <string_view>

namespace {
// Начальные состояния по зачётной нумерации. Время и сетку задаёт TOML.
struct RiemannPreset {
  std::string_view name;
  double x0;
  EulerPrimitiveState left, right;
};
constexpr RiemannPreset presets[] = {
  {"sod",   .5, {1, 0, 1},                   {.125, 0, .1}},
  {"toro1", .3, {1, .75, 1},                 {.125, 0, .1}},
  {"toro2", .5, {1, -2, .4},                 {1, 2, .4}},
  {"toro3", .5, {1, 0, 1000},                {1, 0, .01}},
  {"toro4", .4, {5.99924, 19.5975, 460.894}, {5.99242, -6.19633, 46.095}},
  {"toro5", .8, {1, -19.59745, 1000},        {1, -19.59745, .01}},
};

struct ConfigError : std::invalid_argument {
  std::string key;
  ConfigError(const std::string& path, const std::string& message)
      : std::invalid_argument(path + ": " + message), key(path) {}
};

// Для отсутствующего ключа указываем строку ближайшей существующей секции.
std::size_t sourceLine(const toml::table& root, std::string path) {
  if (path.compare(0, 5, "root.") == 0) path.erase(0, 5);
  while (!path.empty()) {
    if (const auto* node = root.at_path(path).node())
      return node->source().begin.line;
    const auto dot = path.rfind('.');
    if (dot == std::string::npos) break;
    path.resize(dot);
  }
  return 1;
}

/*
 * Добавляет путь к неверному полю в диагностическое исключение.
 */
[[noreturn]] void fail(const std::string& path, const std::string& message) {
  throw ConfigError(path, message);
}
/*
 * Отклоняет поля TOML, не разрешённые в данной секции.
 */
void keys(const toml::table& table, const std::string& path,
          std::initializer_list<std::string_view> allowed) {
  for (const auto& [key, node] : table) {
    (void)node;
    if (std::find(allowed.begin(), allowed.end(), key.str()) == allowed.end())
      fail(path + "." + std::string(key.str()), "unknown or inapplicable field");
  }
}
/*
 * Возвращает обязательное поле секции или сообщает его полный путь.
 */
const toml::node& required(const toml::table& t, std::string_view key, std::string_view path) {
  const auto* node = t.get(key);
  if (!node) fail(std::string(path) + "." + std::string(key), "required field missing");
  return *node;
}
/*
 * Проверяет, что обязательное поле является таблицей TOML.
 */
const toml::table& table(const toml::table& t, std::string_view key, std::string_view path) {
  const auto* value = required(t, key, path).as_table();
  if (!value) fail(std::string(path) + "." + std::string(key), "expected table");
  return *value;
}
/*
 * Читает непустую строку без NUL для имени, метода или пути.
 */
std::string string(const toml::node& n, const std::string& path) {
  auto value = n.value_exact<std::string>();
  if (!value || value->find_first_not_of(" \t\r\n") == std::string::npos ||
      value->find('\0') != std::string::npos)
    fail(path, "expected nonempty string without NUL");
  return *value;
}
/*
 * Проверяет поле со строго заданным строковым значением.
 */
void choice(const toml::table& t, std::string_view key, const std::string& path,
            const std::string& expected) {
  const auto value = string(required(t, key, path), path + "." + std::string(key));
  if (value != expected)
    fail(path + "." + std::string(key), "unsupported '" + value + "'; expected '" + expected + "'");
}
/*
 * Читает конечное число из целочисленного или вещественного узла TOML.
 */
double number(const toml::node& n, const std::string& path) {
  if (!n.is_number()) fail(path, "expected number");
  const double v = n.is_integer() ? static_cast<double>(*n.value_exact<std::int64_t>())
                                  : *n.value_exact<double>();
  if (!std::isfinite(v)) fail(path, "must be finite");
  return v;
}
/*
 * Находит числовое поле в таблице и проверяет его тип.
 */
double number(const toml::table& t, std::string_view key, const std::string& path) {
  return number(required(t, key, path), path + "." + std::string(key));
}
/*
 * Читает положительный размер, помещающийся в std::size_t.
 */
std::size_t positiveInteger(const toml::node& n, const std::string& path) {
  auto v = n.value_exact<std::int64_t>();
  if (!v || *v <= 0 || static_cast<std::uint64_t>(*v) >= std::numeric_limits<std::size_t>::max())
    fail(path, "expected positive representable integer");
  return static_cast<std::size_t>(*v);
}
/*
 * Читает пару границ области; allowEqual разрешает нулевую длительность.
 */
std::pair<double,double> interval(const toml::table& t, std::string_view key, bool allowEqual) {
  const std::string path = "domain." + std::string(key);
  const auto* array = required(t, key, "domain").as_array();
  if (!array || array->size() != 2) fail(path, "expected two numbers");
  const double a = number(*array->get(0), path), b = number(*array->get(1), path);
  if (b < a || (!allowEqual && b == a) || !std::isfinite(b-a))
    fail(path, "invalid interval");
  return {a,b};
}
/*
 * Читает физически допустимое состояние (rho, u, p) из TOML.
 */
EulerPrimitiveState primitive(const toml::table& t, const std::string& path, const EulerEquations& gas) {
  keys(t, path, {"density", "velocity", "pressure"});
  EulerPrimitiveState w{number(t,"density",path), number(t,"velocity",path), number(t,"pressure",path)};
  if (w.density <= 0) fail(path+".density","must be positive");
  if (w.pressure <= 0) fail(path+".pressure","must be positive");
  try { gas.toConservative(w); gas.soundSpeed(w); }
  catch (const std::exception& e) { fail(path,e.what()); }
  return w;
}
}

/* Преобразует разобранный TOML в параметры точного или сеточного расчёта.
 * Проверяет допустимые поля и физические значения; вычислительные объекты
 * создаются позже в runEuler() или runFiniteVolume().
 */
EulerConfig parseEulerConfig(const toml::table& root, const std::filesystem::path& baseDirectory) try {
  const auto version = required(root,"config_version","root").value_exact<std::int64_t>();
  if (!version || (*version != 3 && *version != 4))
    fail("config_version", "expected 3 (exact) or 4 (finite volume)");
  // v3: точки для точного профиля; v4: физические ячейки и шаги времени.
  const bool gridRun = *version == 4;
  if (gridRun)
    keys(root,"root",{"config_version","problem","parameters","domain","grid","initials","solver","output","boundaries"});
  else
    keys(root,"root",{"config_version","problem","parameters","domain","grid","initials","solver","output"});
  const auto& problem = table(root,"problem","root");
  keys(problem,"problem",{"type"}); choice(problem,"type","problem","euler_1d");
  EulerConfig c;
  const auto& parameters = table(root,"parameters","root");
  keys(parameters,"parameters",{"gamma"});
  c.gamma = number(parameters,"gamma","parameters");
  if (c.gamma <= 1.0) fail("parameters.gamma","must exceed one");
  const EulerEquations gas(c.gamma);
  const auto& domain = table(root,"domain","root");
  keys(domain,"domain",{"x","t"});
  const auto x = interval(domain,"x",false), t = interval(domain,"t",true);
  c.xMin=x.first; c.xMax=x.second; c.tStart=t.first; c.tEnd=t.second;
  const auto& grid = table(root,"grid","root");
  const std::string countName = gridRun ? "cells" : "points";
  keys(grid,"grid",{countName});
  const auto count = positiveInteger(required(grid,countName,"grid"),"grid."+countName);
  if (!gridRun) c.points = count;
  const double dx = (c.xMax-c.xMin)/static_cast<double>(count);
  if (!(dx > 0.0) || c.xMin + dx == c.xMin || c.xMax - dx == c.xMax)
    fail("grid."+countName,"grid spacing cannot be represented on this domain");
  const auto& initials = table(root,"initials","root");
  const auto type = string(required(initials,"type","initials"),"initials.type");
  c.entropyWave = gridRun && (type == "entropy_wave" || type == "smooth");
  if (type == "riemann") {
    keys(initials,"initials",{"type","discontinuity","left","right"});
    c.discontinuity = number(initials,"discontinuity","initials");
    if (!(c.discontinuity > c.xMin && c.discontinuity < c.xMax))
      fail("initials.discontinuity","must lie strictly inside domain.x");
    c.left=primitive(table(initials,"left","initials"),"initials.left",gas);
    c.right=primitive(table(initials,"right","initials"),"initials.right",gas);
  } else if (c.entropyWave) {
    keys(initials,"initials",{"type"});
  } else {
    const auto preset = std::find_if(std::begin(presets), std::end(presets),
        [&](const RiemannPreset& p) { return p.name == type; });
    if (preset == std::end(presets))
      fail("initials.type", "unsupported initial conditions '" + type + "'");
    keys(initials,"initials",{"type"});
    if (c.xMin != 0 || c.xMax != 1)
      fail("domain.x","named Riemann problems require [0, 1]; use initials.type = riemann for custom data");
    c.discontinuity = preset->x0;
    c.left = preset->left;
    c.right = preset->right;
  }
  const auto& solver=table(root,"solver","root");
  if (gridRun) {
    keys(solver,"solver",{"method","scheme","flux","cfl","exact","start","limit","predictor",
                          "time","reconstruction_variables","positivity","kappa","alternate"});
    choice(solver,"method","solver","finite_volume");
    auto scheme = string(required(solver,"scheme","solver"),"solver.scheme");
    if (scheme == "gk") scheme = "godunov_kolgan";
    if (scheme == "gkr") scheme = "godunov_kolgan_rodionov";
    if (scheme != "godunov" && scheme != "godunov_kolgan" && scheme != "godunov_kolgan_rodionov"
        && scheme != "semenov" && scheme != "eno3" && scheme != "weno5" && scheme != "maccormack")
      fail("solver.scheme","expected godunov, gk (godunov_kolgan), gkr (godunov_kolgan_rodionov), "
                           "semenov, eno3, weno5 or maccormack");
    const bool maccormack = scheme == "maccormack";
    std::string start = "minmod", limit = "sequential";
    bool predictor = true;
    if (solver.contains("start") || solver.contains("limit") || solver.contains("predictor")) {
      if (scheme != "semenov") fail("solver.start","start, limit and predictor require scheme = semenov");
      if (const auto* node = solver.get("predictor")) {
        const auto value = node->value<bool>();
        if (!node->is_boolean() || !value) fail("solver.predictor","expected true or false");
        predictor = *value;
      }
      if (solver.contains("start")) start = string(*solver.get("start"),"solver.start");
      if (solver.contains("limit")) limit = string(*solver.get("limit"),"solver.limit");
      if (start != "zero" && start != "minmod" && start != "vanleer")
        fail("solver.start","expected zero, minmod or vanleer");
      if (limit != "sequential" && limit != "simultaneous")
        fail("solver.limit","expected sequential or simultaneous");
    }
    const auto flux = solver.contains("flux") ? string(*solver.get("flux"),"solver.flux")
                                              : std::string(maccormack ? "none" : "exact");
    // У Мак-Кормака поток — значение F(U) в узле, задача Римана не решается.
    if (maccormack && flux != "none") fail("solver.flux","maccormack requires flux = none");
    if (!maccormack && !supportsRiemannFlux(flux))
      fail("solver.flux","unsupported '" + flux + "'; available: " + availableRiemannFluxNames());
    const auto cfl = number(solver,"cfl","solver");
    if (cfl <= 0) fail("solver.cfl","must be positive");
    const auto& boundaries = table(root,"boundaries","root");
    keys(boundaries,"boundaries",{"left","right"});
    const auto boundaryType = [&](const std::string& side) {
      const auto path = "boundaries." + side;
      const auto& settings = table(boundaries,side,"boundaries");
      keys(settings,path,{"type"});
      auto type = string(required(settings,"type",path),path+".type");
      if (type != "transmissive" && type != "periodic" && type != "reflective")
        fail(path+".type","expected transmissive, periodic or reflective");
      return type;
    };
    const auto left = boundaryType("left"), right = boundaryType("right");
    if (left != right) fail("boundaries.right.type","left and right boundaries must have the same type");
    if (c.entropyWave && left != "periodic")
    // Наличие c.grid — признак сеточной ветки для main.cpp.
      fail("boundaries.left.type", "entropy_wave requires periodic boundaries");
    c.grid = EulerGridConfig{count,cfl,scheme,left,flux,start,limit,predictor};
    const bool highOrder = scheme == "eno3" || scheme == "weno5";
    if (const auto* node = solver.get("time")) {
      const auto time = string(*node,"solver.time");
      if (time != "euler" && time != "rk3") fail("solver.time","expected euler or rk3");
      // Предиктор уже даёт второй порядок по времени внутри одного шага.
      if (time == "rk3" && (maccormack || scheme == "godunov_kolgan_rodionov" ||
                            (scheme == "semenov" && predictor)))
        fail("solver.time","rk3 requires a scheme without predictor");
      c.grid->time = time;
    } else {
      c.grid->time = highOrder ? "rk3" : "euler";
    }
    if (const auto* node = solver.get("reconstruction_variables")) {
      const auto variables = string(*node,"solver.reconstruction_variables");
      if (variables != "primitive" && variables != "conservative" && variables != "characteristic")
        fail("solver.reconstruction_variables","expected primitive, conservative or characteristic");
      if (scheme == "godunov" || maccormack)
        fail("solver.reconstruction_variables", scheme + " has no reconstruction");
      c.grid->reconstruction = variables;
    }
    if (const auto* node = solver.get("positivity")) {
      const auto value = node->value<bool>();
      if (!node->is_boolean() || !value) fail("solver.positivity","expected true or false");
      if (!highOrder) fail("solver.positivity","positivity requires scheme = eno3 or weno5");
      c.grid->positivity = *value;
    }
    if (solver.contains("kappa") || solver.contains("alternate")) {
      if (!maccormack) fail("solver.kappa","kappa and alternate require scheme = maccormack");
      if (solver.contains("kappa")) {
        c.grid->kappa = number(solver,"kappa","solver");
        if (c.grid->kappa < 0) fail("solver.kappa","must be non-negative");
      }
      if (const auto* node = solver.get("alternate")) {
        const auto value = node->value<bool>();
        if (!node->is_boolean() || !value) fail("solver.alternate","expected true or false");
        c.grid->alternate = *value;
      }
    }
    if (maccormack && cfl > 1) fail("solver.cfl","maccormack requires cfl <= 1");
  } else {
    keys(solver,"solver",{"method","exact"});
    choice(solver,"method","solver","exact_riemann");
  }
  if (solver.contains("exact")) {
    const auto& exact=table(solver,"exact","solver");
    keys(exact,"solver.exact",{"pressure_rtol","max_iterations"});
    if (const auto* n=exact.get("pressure_rtol")) c.exact.pressureRtol=number(*n,"solver.exact.pressure_rtol");
    if (const auto* n=exact.get("max_iterations")) c.exact.maxIterations=positiveInteger(*n,"solver.exact.max_iterations");
    if (c.exact.pressureRtol <= 0.0)
      fail("solver.exact.pressure_rtol","must be positive");
  }
  if (root.contains("output")) {
    const auto& out=table(root,"output","root");
    keys(out,"output",{"directory","format","fields"});
    choice(out,"format","output","csv");
    EulerOutputConfig output;
    const auto directory = string(required(out,"directory","output"),"output.directory");
    output.directory=std::filesystem::absolute(baseDirectory / directory).lexically_normal();
    if (out.contains("fields")) {
      const auto* fields=required(out,"fields","output").as_array();
      if (!fields || fields->empty()) fail("output.fields","expected nonempty array");
      const std::set<std::string> allowed{"density","momentum","energy","velocity","pressure"};
      std::set<std::string> seen;
      output.fields.clear();
      for (const auto& n : *fields) {
        const auto name=string(n,"output.fields");
        if (!allowed.count(name) || !seen.insert(name).second)
          fail("output.fields","unknown or duplicate field '"+name+"'");
        output.fields.push_back(name);
      }
    }
    c.output=std::move(output);
  }
  return c;
} catch (const ConfigError& e) {
  throw std::invalid_argument("line " + std::to_string(sourceLine(root, e.key)) + ": " + e.what());
}

/* Читает конфигурацию из файла, разрешая пути относительно его каталога.
 * Аргумент CLI --output-dir обрабатывается отдельно в main.cpp.
 */
// CHECK: INPUT_PARSE
EulerConfig readEulerConfig(const std::filesystem::path& path) {
  const auto absolute=std::filesystem::absolute(path).lexically_normal();
  try {
    return parseEulerConfig(toml::parse_file(absolute.string()),absolute.parent_path());
  } catch (const toml::parse_error& e) {
    throw std::invalid_argument(absolute.string() + ": line " +
        std::to_string(e.source().begin.line) + ": " + std::string(e.description()));
  } catch (const std::invalid_argument& e) {
    throw std::invalid_argument(absolute.string() + ": " + e.what());
  }
}
