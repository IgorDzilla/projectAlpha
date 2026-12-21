#include "../RunTiming.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>

#include "TransportRun.hpp"
#include "numerics/diagnostics/TransportMetrics.hpp"
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/methods/HopfOperator.hpp"
#include "numerics/problems/TransportProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

namespace {
std::ofstream output(const std::filesystem::path& path) {
  std::ofstream file(path);
  file.exceptions(std::ios::failbit | std::ios::badbit);
  file << std::setprecision(17);
  return file;
}

struct ReconstructionError {
  double l1 = 0, linf = 0;
  std::size_t cells = 0, passes = 0;
};

/* Погрешность max|p(x) - sin 2πx| по ячейкам, не являющимся экстремумами (§15б.11).
 * L1 — интеграл |p - u| по тем же ячейкам.
 */
ReconstructionError sineReconstruction(const CartesianMesh<1>& mesh, const State<1>& state,
                                       TransportSlopes slopes) {
  constexpr double pi = 3.14159265358979323846;
  constexpr int samples = 64;
  const auto& field = state.component(0);
  const auto n = field.size();
  const double h = mesh.step()[0];
  std::vector<double> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = field[i];
  const auto s = reconstruction::cellSlopes(u, slopes.start, slopes.limit, true);
  ReconstructionError error;
  error.passes = s.passes;
  for (std::size_t i = 0; i < n; ++i) {
    const double left = u[i] - u[(i + n - 1) % n], right = u[(i + 1) % n] - u[i];
    if (left * right <= 0) continue;
    ++error.cells;
    const double center = mesh.cellCenter(i)[0];
    double integral = 0;
    for (int k = 0; k <= samples; ++k) {
      const double xi = static_cast<double>(k) / samples - 0.5;
      const double e = std::abs(u[i] + s.values[i] * xi - std::sin(2 * pi * (center + xi * h)));
      error.linf = std::max(error.linf, e);
      integral += (k == 0 || k == samples ? 0.5 : 1.0) * e;
    }
    error.l1 += integral * h / samples;
  }
  return error;
}

constexpr double hopfPi = 3.14159265358979323846;
double hopfInitial(double x) { return 0.5 + 0.25 * std::sin(2 * hopfPi * x); }

/* Точное решение Хопфа до опрокидывания: u = u0(ξ), x = ξ + t u0(ξ) (метод Ньютона).
 * Производная 1 + t u0'(ξ) положительна при t < 2/π.
 */
Field<double, 1> hopfExact(const CartesianMesh<1>& mesh, double t) {
  if (t * 0.5 * hopfPi >= 1) throw std::invalid_argument("Hopf exact solution requires t < 2/pi");
  Field<double, 1> exact(mesh);
  for (std::size_t i = 0; i < mesh.cellCount(); ++i) {
    const double x = mesh.cellCenter(i)[0];
    double xi = x - 0.5 * t;
    for (int k = 0; k < 100; ++k) {
      const double g = xi + t * hopfInitial(xi) - x;
      const double step = g / (1 + t * 0.5 * hopfPi * std::cos(2 * hopfPi * xi));
      xi -= step;
      if (std::abs(step) < 1e-15) break;
    }
    exact[i] = hopfInitial(xi);
  }
  return exact;
}
}  // namespace

void runTransport(const TransportConfig& config) {
  namespace fs = std::filesystem;
  const auto& dir = config.output;
  if (!dir.empty() && fs::exists(dir) &&
      (!fs::is_directory(dir) || !fs::is_empty(dir)))
    throw std::invalid_argument("Output directory must be new or empty");

  const double dx = 1.0 / config.cells;
  CartesianMesh<1> mesh({0}, {dx}, {config.cells});
  TransportEquation1D model(config.speed);
  auto problem = config.profile == "sine" ? TransportProblem1D::sine()
                                          : TransportProblem1D::composite();
  // Хопф: значения в узлах x_i = (i + 1/2) dx, а не средние по ячейкам.
  auto initial = problem.initialState(mesh, config.start);
  if (config.hopf)
    for (std::size_t i = 0; i < config.cells; ++i)
      initial.component(0)[i] = hopfInitial(mesh.cellCenter(i)[0]);
  std::unique_ptr<SpatialOperator<1>> spatial;
  const TransportOperator1D* linear = nullptr;
  if (config.hopf) {
    spatial = std::make_unique<HopfOperator1D>(
        mesh, config.cfl,
        config.scheme == TransportScheme::MacCormack ? HopfScheme::MacCormack : HopfScheme::Upwind,
        config.alternate);
  } else {
    auto op = std::make_unique<TransportOperator1D>(
        mesh, model, config.cfl, config.scheme, config.limiter, config.slopes, config.alternate);
    linear = op.get();
    spatial = std::move(op);
  }
  ExplicitSolver<1> solver(initial, std::move(spatial),
                           std::make_unique<ExplicitEuler<1>>(),
                           std::numeric_limits<double>::max());
  transport::History history(dx);
  RunOptions options;
  // У Хопфа шаг зависит от max|u| слоя; у линейного переноса он постоянен.
  options.fixedStep = !config.hopf;
  std::ostringstream report;
  const double seconds = timing::measure(&report, [&] {
    solver.run(config.end, [&](const State<1>& state) { history.observe(state); }, options);
  });

  const auto& final = solver.state();
  const auto exact = config.hopf ? hopfExact(mesh, final.time() - config.start)
      : problem.exactAverage(mesh, model, final.time() - config.start);
  const auto error = transport::error(final.component(0), exact, dx);
  report << std::setprecision(17)
         << "status=complete\nscheme=" << config.schemeName
         << "\nequation=" << (config.hopf ? "hopf" : "linear_transport")
         << "\nrepresentation=" << (config.hopf ? "nodes" : "cell_averages")
         << "\nprofile=" << config.profile << "\nspeed=" << config.speed
         << "\ncells=" << config.cells << "\ncfl=" << config.cfl
         << "\ninitial_time=" << config.start << "\nfinal_time=" << final.time()
         << "\naccepted_steps=" << solver.acceptedSteps()
         << "\nintegration_seconds=" << seconds
         << "\ntiming_includes_history=1\ntiming_includes_io=0\ninitial_mass="
         << history.samples().front().mass
         << "\nfinal_mass=" << history.samples().back().mass
         << "\nTV_growth=" << history.maxGrowth()
         << "\ntv_max_step=" << history.maxStep() << "\nL1=" << error.l1
         << "\nLinf=" << error.linf << '\n';
  if (config.scheme == TransportScheme::MacCormack) report << "alternate=" << config.alternate << '\n';
  if (config.scheme == TransportScheme::Slopes) {
    const auto& diagnostics = *linear;
    report << "slope_start=" << reconstruction::slopeStartName(config.slopes.start)
           << "\nslope_limit=" << reconstruction::slopeLimitName(config.slopes.limit)
           << "\nlimit_reconstructions=" << diagnostics.reconstructions()
           << "\nlimit_passes_max=" << diagnostics.maxPasses() << "\nlimit_passes_mean="
           << (diagnostics.reconstructions()
                   ? static_cast<double>(diagnostics.totalPasses()) / diagnostics.reconstructions()
                   : 0.0)
           << '\n';
    if (config.profile == "sine") {
      const auto recon = sineReconstruction(mesh, initial, config.slopes);
      report << "recon_L1=" << recon.l1 << "\nrecon_Linf=" << recon.linf
             << "\nrecon_cells=" << recon.cells << "\nrecon_passes=" << recon.passes << '\n';
    }
  }
  if (!dir.empty()) {
    fs::create_directories(dir);
    auto solution = output(dir / "solution.csv");
    solution << "time,cell,x,u,u_exact,error\n";
    auto writeLayer = [&](const State<1>& state,
                          const Field<double, 1>& reference) {
      for (std::size_t i = 0; i < config.cells; ++i) {
        double u = state.component(0)[i];
        solution << state.time() << ',' << i << ',' << mesh.cellCenter(i)[0]
                 << ',' << u << ',' << reference[i] << ','
                 << std::abs(u - reference[i]) << '\n';
      }
    };
    writeLayer(initial, initial.component(0));
    if (solver.acceptedSteps()) writeLayer(final, exact);
    solution.close();
    auto trace = output(dir / "history.csv");
    trace << "step,time,tv,tv_growth,mass\n";
    std::size_t step = 0;
    for (const auto& s : history.samples())
      trace << step++ << ',' << s.time << ',' << s.tv << ',' << s.growth << ','
            << s.mass << '\n';
    trace.close();
    auto metadata = output(dir / "run.txt");
    metadata << report.str();
    metadata.close();
  }
  std::cout << report.str();
}
