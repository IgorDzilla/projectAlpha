#include "../RunTiming.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>

#include "TransportRun.hpp"
#include "numerics/diagnostics/TransportMetrics.hpp"
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/problems/TransportProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

namespace {
std::ofstream output(const std::filesystem::path& path) {
  std::ofstream file(path);
  file.exceptions(std::ios::failbit | std::ios::badbit);
  file << std::setprecision(17);
  return file;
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
  const auto initial = problem.initialState(mesh, config.start);
  auto spatial = std::make_unique<TransportOperator1D>(
      mesh, model, config.cfl, config.scheme, config.limiter);
  ExplicitSolver<1> solver(initial, std::move(spatial),
                           std::make_unique<ExplicitEuler<1>>(),
                           std::numeric_limits<double>::max());
  transport::History history(dx);
  RunOptions options;
  options.fixedStep = true;
  const int threadsBefore = timing::processThreads();
  const auto begin = std::chrono::steady_clock::now();
  solver.run(
      config.end, [&](const State<1>& state) { history.observe(state); },
      options);
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - begin)
          .count();
  const int threadsAfter = timing::processThreads();

  const auto& final = solver.state();
  const auto exact =
      problem.exactAverage(mesh, model, final.time() - config.start);
  const auto error = transport::error(final.component(0), exact, dx);
  std::ostringstream report;
  timing::report(report, threadsBefore, threadsAfter);
  report << std::setprecision(17)
         << "status=complete\nscheme=" << config.schemeName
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
