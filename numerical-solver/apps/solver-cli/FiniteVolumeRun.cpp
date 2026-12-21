#include "../RunTiming.hpp"
#include "FiniteVolumeRun.hpp"
#include "RiemannFluxFactory.hpp"

#include <chrono>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/io/CsvResultWriter.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

namespace {
/* Создаёт схему реконструкции по имени из TOML.
 * Выбор потока не зависит от реконструкции.
 */
std::unique_ptr<EulerFaceScheme> makeScheme(const std::string& name, double slopeScale,
    EulerReconstruction variables) {
  if (name == "godunov") return std::make_unique<GodunovScheme>();
  if (name == "godunov_kolgan") return std::make_unique<GodunovKolganScheme>(slopeScale, variables);
  if (name == "godunov_kolgan_rodionov") return std::make_unique<GodunovKolganRodionovScheme>(slopeScale, variables);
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

std::array<double,5> primitiveValues(const EulerPrimitiveState& w, double gamma) {
  return {w.density, w.velocity, w.pressure, w.pressure / ((gamma-1)*w.density),
          w.pressure / std::pow(w.density,gamma)};
}

void writeHistory(std::ostream& out, const State<1>& state, std::size_t step,
                  const EulerConfig& c, const std::optional<RiemannSolution>& reference) {
  const EulerEquations gas(c.gamma);
  const double dx = (c.xMax-c.xMin)/state.mesh().cellCount();
  const double elapsed = state.time() - c.tStart;
  double lo = 1, hi = 0;
  std::array<double,5> plateau{};
  if (reference) {
    const bool left = reference->leftWave.type == RiemannWaveType::Shock;
    const auto& wave = left ? reference->leftWave : reference->rightWave;
    if (wave.type == RiemannWaveType::Shock) {
      const double shock = c.discontinuity + elapsed * wave.headSpeed;
      const double contact = c.discontinuity + elapsed * reference->contactSpeed;
      lo = left ? shock + 4*dx : std::max(shock - 0.12,contact + 4*dx);
      hi = left ? std::min(shock + 0.12,contact - 4*dx) : shock - 4*dx;
      plateau = primitiveValues(left ? reference->starLeft : reference->starRight,c.gamma);
    }
  }
  std::array<double,5> tv{}, previous{}, amplitude{};
  double minRho = std::numeric_limits<double>::max(), minP = minRho;
  double centerE = 0, centerS = 0, uDeviation = 0, pDeviation = 0;
  std::size_t windowCells = 0;
  for (std::size_t i = 0; i < state.mesh().cellCount(); ++i) {
    const auto values = primitiveValues(gas.toPrimitive(eulerCell(state,i)),c.gamma);
    const double x = state.mesh().cellCenter(i)[0];
    for (std::size_t field = 0; field < values.size(); ++field) {
      if (i > 0) tv[field] += std::abs(values[field] - previous[field]);
      if (x >= lo && x <= hi) amplitude[field] = std::max(amplitude[field],std::abs(values[field]-plateau[field]));
    }
    if (x >= lo && x <= hi) ++windowCells;
    if (std::abs(x-c.discontinuity) <= dx) {
      centerE = std::max(centerE,values[3]);
      centerS = std::max(centerS,values[4]);
    }
    minRho = std::min(minRho,values[0]);
    minP = std::min(minP,values[2]);
    uDeviation = std::max(uDeviation,std::abs(values[1]-1));
    pDeviation = std::max(pDeviation,std::abs(values[2]-1));
    previous = values;
  }
  out << step << ',' << state.time();
  for (double value : tv) out << ',' << value;
  out << ',' << minRho << ',' << minP << ',' << uDeviation << ',' << pDeviation
      << ',' << centerE << ',' << centerS << ',' << windowCells;
  for (double value : amplitude)
    out << ',' << (windowCells ? value : std::numeric_limits<double>::quiet_NaN());
  out << '\n';
}

State<1> entropyState(const CartesianMesh<1>& mesh, double time, double gamma) {
  State<1> state(mesh, {"density", "momentum", "energy"}, time);
  state.component(0) = entropyDensity(mesh, 0);
  state.component(1) = state.component(0); // u = 1
  for (std::size_t i = 0; i < mesh.cellCount(); ++i)
    state.component(2)[i] = 1 / (gamma - 1) + 0.5 * state.component(0)[i]; // p = 1
  return state;
}
}  // namespace

/* Собирает сеточный расчёт и доводит его до c.tEnd.
 * Создаёт сетку, начальные средние, оператор, интегратор и CSV-наблюдатель;
 * после завершения сравнивает плотность с точным эталоном.
 */
FiniteVolumeRunResult runFiniteVolume(const EulerConfig& c, FiniteVolumeRunOptions options) {
  if (options.history && !c.output)
    throw std::invalid_argument("--history requires an output directory");
  // Сетка должна жить дольше всех объектов, которые хранят ссылку на неё.
  const auto& grid = c.grid.value();
  auto flux = makeRiemannFlux(grid.flux, c.gamma, c.exact);
  const auto physicalPerFace = flux->physicalFluxesPerSolve();
  const CartesianMesh<1> mesh({c.xMin}, {(c.xMax - c.xMin) / grid.cells},
                              {grid.cells});
  const auto boundary = grid.boundary == "periodic"
                            ? EulerBoundary::Periodic
                            : EulerBoundary::Transmissive;
  auto spatial = std::make_unique<FiniteVolume>(
      mesh, std::move(flux), grid.cfl,
      makeScheme(grid.scheme, options.slopeScale, options.reconstruction), boundary);
  // После передачи оператора решателю читаем его счётчики через эту ссылку.
  const auto& diagnostics = *spatial;
  auto initial = c.entropyWave ? entropyState(mesh, c.tStart, c.gamma)
      : RiemannProblem1D(c.left, c.right, c.discontinuity, c.gamma).initialState(mesh, c.tStart);
  ExplicitSolver<1> solver(std::move(initial), std::move(spatial),
                           std::make_unique<ExplicitEuler<1>>(),
                           std::numeric_limits<double>::max());

  const std::uint64_t riemannPerStep = static_cast<std::uint64_t>(grid.cells)
      + (boundary == EulerBoundary::Transmissive ? 1 : 0);
  const std::uint64_t predictorFluxes = grid.scheme == "godunov_kolgan_rodionov"
      ? 2 * static_cast<std::uint64_t>(grid.cells) : 0;
  const std::uint64_t fluxesPerStep = riemannPerStep * physicalPerFace + predictorFluxes;

  // Без [output] расчёт выполняется в памяти. Для --history нужен каталог вывода.
  std::unique_ptr<CsvResultWriter> writer;
  std::ofstream meta;
  std::ofstream history;
  std::optional<RiemannSolution> historyReference;
  if (c.output) {
    writer = std::make_unique<CsvResultWriter>(c.output->directory, c.gamma,
                                               c.output->fields);
    meta.exceptions(std::ios::failbit | std::ios::badbit);
    meta.open(c.output->directory / "run.txt");
    meta << std::setprecision(17)
         << "model=euler_1d\nmethod=finite_volume\nrepresentation=cell_averages\n"
         << "scheme=" << grid.scheme << "\nflux=" << grid.flux << "\nlimiter=" << (grid.scheme == "godunov" ? "none" : "minmod")
         << "\nreconstruction=" << (grid.scheme == "godunov" ? "constant" :
             std::string(reconstructionName(options.reconstruction)) + "_linear")
         << "\ncells=" << grid.cells << "\ncfl=" << grid.cfl << "\nboundary=" << grid.boundary
         << "\nx_min=" << c.xMin << "\nx_max=" << c.xMax
         << "\ngamma=" << c.gamma << "\nt_start=" << c.tStart << "\nt_end=" << c.tEnd
         << "\nslope_scale=" << options.slopeScale
         << "\nreconstruction_variables=" << (grid.scheme == "godunov" ? "none" : reconstructionName(options.reconstruction))
         << "\ntiming_includes_history=" << options.history << '\n';
  }
  if (options.history) {
    history.exceptions(std::ios::failbit | std::ios::badbit);
    history.open(c.output->directory / "history.csv");
    history << std::setprecision(17)
            << "step,time,tv_density,tv_velocity,tv_pressure,tv_internal_energy,tv_entropy,"
            << "min_density,min_pressure,max_u_deviation,max_p_deviation,center_e,center_s,shock_cells,"
            << "shock_density_amplitude,shock_velocity_amplitude,shock_pressure_amplitude,"
            << "shock_energy_amplitude,shock_entropy_amplitude\n";
    if (!c.entropyWave)
      historyReference = ExactEulerRiemannSolver(c.gamma,c.exact).solve(c.left,c.right);
  }
  double lastSavedTime = c.tStart;
  auto saveLayer = [&](const State<1>& layer) {
    if (writer && layer.time() > lastSavedTime) {
      writer->write(layer);
      lastSavedTime = layer.time();
    }
  };
  auto finish = [&](const char* status) {
    if (writer)
      meta << "status=" << status << "\nfinal_time=" << solver.state().time()
           << "\nreplacements=" << diagnostics.replacements() << "\nsnapshots=" << writer->snapshots()
           << "\naccepted_steps=" << solver.acceptedSteps()
           << "\nriemann_solves=" << diagnostics.riemannSolves()
           << "\nphysical_flux_evaluations=" << diagnostics.physicalFluxEvaluations()
           << "\nexpected_riemann_solves=" << riemannPerStep * solver.acceptedSteps()
           << "\nexpected_physical_flux_evaluations=" << fluxesPerStep * solver.acceptedSteps()
           << '\n' << std::flush;
  };
  std::optional<DensityMetrics> metrics;
  double integrationSeconds = 0.0;
  try {
    // Начальный и конечный слои записываем за пределами измеряемого интервала.
    if (writer) writer->write(solver.state());
    Solver<1>::Observer observer;
    double nextSave = c.tStart + (c.tEnd-c.tStart)/20;
    if (options.history) {
      observer = [&](const State<1>& layer) {
        const auto step = solver.acceptedSteps();
        writeHistory(history,layer,step,c,historyReference);
        if ((step > 0 && step <= 16 && (step & (step-1)) == 0) || layer.time() >= nextSave) {
          saveLayer(layer);
          nextSave = layer.time() + (c.tEnd-c.tStart)/20;
        }
      };
    }
    const int threadsBefore = writer ? timing::processThreads() : 0;
    const auto start = std::chrono::steady_clock::now();
    // run() сам подбирает dt по CFL и повторяет шаги до точного c.tEnd.
    solver.run(c.tEnd,observer);
    const auto finishTime = std::chrono::steady_clock::now();
    integrationSeconds = std::chrono::duration<double>(finishTime - start).count();
    if (writer) {
      const int threadsAfter = timing::processThreads();
      saveLayer(solver.state());
      timing::report(meta, threadsBefore, threadsAfter);
      meta << "integration_seconds=" << integrationSeconds << '\n';
    }
  } catch (const std::exception& e) {
    std::ostringstream message;
    message << std::setprecision(17)
            << "finite-volume run after t=" << solver.state().time() << ": "
            << e.what();
    if (writer) meta << "error=" << message.str() << '\n';
    saveLayer(solver.state());
    finish("failed");
    throw std::runtime_error(message.str());
  }
  try {
    // При периодических границах на стыке возникает ещё один разрыв.
    // Эталон одного распада применим к тестам Торо со свободным выходом.
    // Эталон служит только для диагностики и не влияет на обновление ячеек.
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
        meta << "epsilon_n=" << metrics->epsilonN << "\nlinf=" << metrics->linf << "\ntv_numerical=" << metrics->tvNumerical
             << "\ntv_exact=" << metrics->tvExact << "\ntv_plus=" << metrics->tvPlus() << '\n';
      else
        meta << "density_metrics=unavailable_periodic_riemann_reference\n";
    }
  } catch (const std::exception& e) {
    if (writer) meta << "error=density reference: " << e.what() << '\n';
    finish("reference_failed");
    throw std::runtime_error(std::string("Final density reference: ") +
                             e.what());
  }
  finish("complete");
  return {solver.state().time(), diagnostics.replacements(), metrics, integrationSeconds,
          solver.acceptedSteps(), diagnostics.riemannSolves(), diagnostics.physicalFluxEvaluations(),
          riemannPerStep * solver.acceptedSteps(), fluxesPerStep * solver.acceptedSteps()};
}
