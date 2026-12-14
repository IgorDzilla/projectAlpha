#include "FiniteVolumeRun.hpp"
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/io/CsvResultWriter.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace {
std::unique_ptr<EulerFaceScheme> makeScheme(const std::string& name) {
  if (name == "godunov") return std::make_unique<GodunovScheme>();
  if (name == "godunov_kolgan") return std::make_unique<GodunovKolganScheme>();
  if (name == "godunov_kolgan_rodionov") return std::make_unique<GodunovKolganRodionovScheme>();
  throw std::invalid_argument("Unknown solver.scheme: " + name);
}

Field<double,1> entropyDensity(const CartesianMesh<1>& mesh, double elapsed) {
  const auto cells = mesh.cellCount();
  const double length = mesh.step()[0] * cells;
  const double pi = std::acos(-1.0);
  const double halfWidth = pi / cells;
  // Точное среднее синуса в ячейке, записанное через её центр.
  const double amplitude = 0.2 * std::sin(halfWidth) / halfWidth;
  const double shift = std::fmod(elapsed, length) / length;
  Field<double,1> density(mesh);
  for (std::size_t i = 0; i < cells; ++i)
    density[i] = 1 + amplitude * std::sin(2 * pi * ((i + 0.5) / cells - shift));
  return density;
}

State<1> entropyState(const CartesianMesh<1>& mesh, double time, double gamma) {
  State<1> state(mesh, {"density", "momentum", "energy"}, time);
  state.component(0) = entropyDensity(mesh, 0);
  state.component(1) = state.component(0); // u = 1
  for (std::size_t i = 0; i < mesh.cellCount(); ++i)
    state.component(2)[i] = 1 / (gamma - 1) + 0.5 * state.component(0)[i]; // p = 1
  return state;
}
}

FiniteVolumeRunResult runFiniteVolume(const EulerConfig& c) {
  const auto& grid = c.grid.value();
  const CartesianMesh<1> mesh({c.xMin}, {(c.xMax-c.xMin)/grid.cells}, {grid.cells});
  const auto boundary = grid.boundary == "periodic" ? EulerBoundary::Periodic : EulerBoundary::Transmissive;
  auto spatial = std::make_unique<FiniteVolume>(mesh, c.gamma, grid.cfl, c.exact,
                                               makeScheme(grid.scheme), boundary);
  const auto& diagnostics = *spatial;
  auto initial = c.entropyWave ? entropyState(mesh, c.tStart, c.gamma)
      : RiemannProblem1D(c.left, c.right, c.discontinuity, c.gamma).initialState(mesh, c.tStart);
  ExplicitSolver<1> solver(std::move(initial), std::move(spatial),
                           std::make_unique<ExplicitEuler<1>>(), std::numeric_limits<double>::max());

  std::unique_ptr<CsvResultWriter> writer;
  std::ofstream meta;
  if (c.output) {
    writer = std::make_unique<CsvResultWriter>(c.output->directory, c.gamma, c.output->fields);
    meta.exceptions(std::ios::failbit | std::ios::badbit);
    meta.open(c.output->directory / "run.txt");
    meta << std::setprecision(17)
         << "model=euler_1d\nmethod=finite_volume\nrepresentation=cell_averages\n"
         << "scheme=" << grid.scheme << "\nlimiter=" << (grid.scheme == "godunov" ? "none" : "minmod")
         << "\nreconstruction=" << (grid.scheme == "godunov" ? "constant" : "primitive_linear")
         << "\ncells=" << grid.cells << "\ncfl=" << grid.cfl << "\nboundary=" << grid.boundary
         << "\nx_min=" << c.xMin << "\nx_max=" << c.xMax
         << "\ngamma=" << c.gamma << "\nt_start=" << c.tStart << "\nt_end=" << c.tEnd << '\n';
  }
  auto finish = [&](const char* status) {
    if (writer)
      meta << "status=" << status << "\nfinal_time=" << solver.state().time()
           << "\nreplacements=" << diagnostics.replacements() << "\nsnapshots=" << writer->snapshots()
           << '\n' << std::flush;
  };
  std::optional<DensityMetrics> metrics;
  try {
    Solver<1>::Observer observer;
    RunOptions options;
    if (writer) {
      options.saveEvery = std::numeric_limits<std::size_t>::max();
      observer = [&](const State<1>& layer) { writer->write(layer); };
    }
    solver.run(c.tEnd, observer, options);
  } catch (const std::exception& e) {
    std::ostringstream message;
    message << std::setprecision(17) << "finite-volume run after t=" << solver.state().time()
            << ": " << e.what();
    if (writer) meta << "error=" << message.str() << '\n';
    finish("failed");
    throw std::runtime_error(message.str());
  }
  try {
    // При периодических границах на стыке возникает ещё один разрыв.
    // Эталон одного распада применим к тестам Торо со свободным выходом.
    const double elapsed = solver.state().time() - c.tStart;
    if (c.entropyWave) {
      metrics = compareDensity(solver.state().component(0), entropyDensity(mesh, elapsed));
    } else if (boundary == EulerBoundary::Transmissive || c.tEnd == c.tStart) {
      const auto reference = riemannDensityAverages(mesh, ExactEulerRiemannSolver(c.gamma,c.exact),
          c.left, c.right, c.discontinuity, elapsed);
      metrics = compareDensity(solver.state().component(0), reference);
    }
    if (writer) {
      if (metrics)
        meta << "epsilon_n=" << metrics->epsilonN << "\ntv_numerical=" << metrics->tvNumerical
             << "\ntv_exact=" << metrics->tvExact << "\ntv_plus=" << metrics->tvPlus() << '\n';
      else
        meta << "density_metrics=unavailable_periodic_riemann_reference\n";
    }
  } catch (const std::exception& e) {
    if (writer) meta << "error=density reference: " << e.what() << '\n';
    finish("reference_failed");
    throw std::runtime_error(std::string("Final density reference: ") + e.what());
  }
  finish("complete");
  return {solver.state().time(), diagnostics.replacements(), metrics};
}
