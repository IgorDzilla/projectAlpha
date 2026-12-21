#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>

#include "numerics/integrators/CavityStepper.hpp"
#include "toml.hpp"

namespace fs = std::filesystem;
namespace {
struct Run {
  CavityOptions o;
  double end, tolerance;
  std::size_t maxSteps, saveEvery;
  fs::path directory;
};

void keys(const toml::table& table, std::initializer_list<std::string_view> names) {
  for (auto& [key, node] : table)
    if (std::find(names.begin(), names.end(), key.str()) == names.end())
      throw std::invalid_argument("Unknown key: " + std::string(key.str()));
}

Run read(const fs::path& path) {
  auto root = toml::parse_file(path.string());
  keys(root, {"problem", "grid", "solver", "output"});
  auto section = [&](const char* name,
                     std::initializer_list<std::string_view> names) -> const toml::table& {
    auto t = root[name].as_table();
    if (!t) throw std::invalid_argument(std::string("Missing section: ") + name);
    keys(*t, names);
    return *t;
  };
  auto number = [](const toml::table& t, const char* key) {
    auto v = t[key].value<double>();
    if (!t[key].is_number() || !v || !std::isfinite(*v))
      throw std::invalid_argument(std::string("Expected finite number: ") + key);
    return *v;
  };
  auto count = [](const toml::table& t, const char* key) {
    auto v = t[key].value_exact<std::int64_t>();
    if (!v || *v < 0 || static_cast<std::uint64_t>(*v) > std::numeric_limits<std::size_t>::max())
      throw std::invalid_argument(std::string("Expected nonnegative integer: ") + key);
    return static_cast<std::size_t>(*v);
  };
  const auto& g = section("grid", {"nx", "ny"});
  const auto& p = section("problem", {"reynolds", "mach", "lid_velocity", "initial_density"});
  const auto& s = section("solver", {"cfl", "alternate", "t_end", "tolerance", "max_steps"});
  const auto& out = section("output", {"directory", "save_every"});
  const auto alternate = s["alternate"].value_exact<bool>();
  const auto dir = out["directory"].value<std::string>();
  if (!alternate || !dir || dir->empty())
    throw std::invalid_argument("Expected solver.alternate and output.directory");
  Run run{{count(g, "nx"), count(g, "ny"), number(p, "reynolds"), number(p, "mach"),
           number(p, "lid_velocity"), number(p, "initial_density"), number(s, "cfl"), *alternate},
          number(s, "t_end"),
          number(s, "tolerance"),
          count(s, "max_steps"),
          count(out, "save_every"),
          path.parent_path() / *dir};
  if (run.end <= 0 || run.tolerance < 0 || !run.maxSteps)
    throw std::invalid_argument("Require t_end > 0, tolerance >= 0 and max_steps > 0");
  return run;
}

std::ofstream file(const fs::path& path) {
  std::ofstream out(path);
  out.exceptions(std::ios::failbit | std::ios::badbit);
  out << std::setprecision(17);
  return out;
}

void snapshot(const CavityStepper& solver, const fs::path& path) {
  auto out = file(path);
  const auto& s = solver.state();
  const auto& r = s.component(0);
  const auto c = solver.soundSpeed();
  out << "time,x,y,density,u,v,pressure\n";
  for (std::size_t k = 0; k < r.size(); ++k) {
    auto x = solver.mesh().nodePosition(k);
    out << s.time() << ',' << x[0] << ',' << x[1] << ',' << r[k] << ',' << s.component(1)[k] / r[k]
        << ',' << s.component(2)[k] / r[k] << ',' << c * c * r[k] << '\n';
  }
  out.close();
}

// Сравниваем поля через единицу времени на шагах одинаковой чётности.
double residual(const State<2>& old, const State<2>& now) {
  double diff = 0;
  for (std::size_t k = 0; k < old.component(0).size(); ++k)
    for (int d : {1, 2})
      diff = std::max(diff, std::abs(now.component(d)[k] / now.component(0)[k] -
                                     old.component(d)[k] / old.component(0)[k]));
  return diff / (now.time() - old.time());
}

void calculate(const Run& run) {
  const auto& o = run.o;
  CavityStepper solver(o);
  const auto& s = solver.state();
  const auto& dir = run.directory;
  fs::create_directories(dir);
  if (!fs::is_empty(dir))
    throw std::invalid_argument("Output directory must be empty: " + dir.string());
  auto meta = file(dir / "run.txt");
  meta << "model=isothermal_cavity_2d\nscheme=maccormack\nnx=" << o.nx << "\nny=" << o.ny
       << "\nreynolds=" << o.reynolds << "\nmach=" << o.mach << "\nlid_velocity=" << o.lidVelocity
       << "\ninitial_density=" << o.initialDensity << "\nsound_speed=" << solver.soundSpeed()
       << "\nmu=" << solver.viscosity() << "\ncfl=" << o.cfl << "\nalternate=" << o.alternate
       << "\nt_end=" << run.end << "\ntolerance=" << run.tolerance << "\nmax_steps=" << run.maxSteps
       << "\nsave_every=" << run.saveEvery << '\n' << std::flush;
  auto history = file(dir / "history.csv");
  history << "step,time,dt,mass,kinetic_energy,max_speed,min_density,max_density,residual\n";
  auto record = [&](double dt, double residual) {
    auto m = solver.metrics();
    history << solver.steps() << ',' << s.time() << ',' << dt << ',' << m.mass << ',' << m.kinetic
            << ',' << m.speed << ',' << m.minDensity << ',' << m.maxDensity << ',';
    if (residual >= 0) history << residual;
    history << '\n' << std::flush;
  };
  State<2> previous = s;
  record(0, -1);
  bool steady = false;
  double sample = .1;
  const auto start = std::chrono::steady_clock::now();
  try {
    while (s.time() < run.end && !steady) {
      if (solver.steps() >= run.maxSteps)
        throw std::runtime_error("Maximum number of steps reached");
      const double dt = solver.advance(run.end);
      double rate = -1;
      if (solver.steps() % 2 == 0 && s.time() - previous.time() >= 1) {
        rate = residual(previous, s);
        steady = rate < run.tolerance;
        previous = s;
      }
      if (s.time() >= sample || s.time() == run.end || rate >= 0) {
        record(dt, rate);
        sample = s.time() + .1;
      }
      if (run.saveEvery && solver.steps() % run.saveEvery == 0 && !steady && s.time() < run.end)
        snapshot(solver, dir / ("step_" + std::to_string(solver.steps()) + ".csv"));
    }
    history.close();
    snapshot(solver, dir / "solution.csv");
  } catch (const std::exception& e) {
    meta << "status=failed\nerror=" << e.what() << "\nfinal_time=" << s.time()
         << "\naccepted_steps=" << solver.steps() << std::endl;
    snapshot(solver, dir / "last_valid.csv");
    throw;
  }
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  meta << "status=complete\nstop=" << (steady ? "steady" : "t_end") << "\nfinal_time=" << s.time()
       << "\naccepted_steps=" << solver.steps() << "\nwall_seconds=" << seconds << '\n';
  meta.close();
  std::cout << "Re=" << o.reynolds << " grid=" << o.nx << "x" << o.ny << " t=" << s.time()
            << " steps=" << solver.steps() << " stop=" << (steady ? "steady" : "t_end")
            << " mass=" << solver.metrics().mass << " seconds=" << seconds << '\n';
}
}  // namespace
int main(int argc, char** argv) {
  try {
    if (argc != 2 && !(argc == 4 && std::string(argv[2]) == "--output-dir"))
      throw std::invalid_argument("Usage: cavity-cli config.toml [--output-dir DIR]");
    auto run = read(argv[1]);
    if (argc == 4) run.directory = argv[3];
    calculate(run);
    return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
