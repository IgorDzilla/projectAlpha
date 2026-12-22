#include "../RunTiming.hpp"
#include "FiniteVolumeRun.hpp"
#include "RiemannFluxFactory.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/integrators/SspRungeKutta3.hpp"
#include "numerics/methods/schemes/HighOrderScheme.hpp"
#include "numerics/io/CsvResultWriter.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/methods/MacCormack.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

namespace {
/* Создаёт схему реконструкции по имени из TOML.
 * Выбор потока не зависит от реконструкции.
 */
std::unique_ptr<EulerFaceScheme> makeScheme(const EulerGridConfig& grid, double slopeScale,
    EulerReconstruction variables) {
  const auto& name = grid.scheme;
  if (name == "godunov") return std::make_unique<GodunovScheme>();
  if (name == "godunov_kolgan") return std::make_unique<GodunovKolganScheme>(slopeScale, variables);
  if (name == "godunov_kolgan_rodionov") return std::make_unique<GodunovKolganRodionovScheme>(slopeScale, variables);
  if (name == "semenov") {
    using reconstruction::SlopeLimit;
    using reconstruction::SlopeStart;
    const auto start = grid.start == "zero" ? SlopeStart::Zero
        : grid.start == "vanleer" ? SlopeStart::VanLeer : SlopeStart::Minmod;
    const auto limit = grid.limit == "simultaneous" ? SlopeLimit::Simultaneous : SlopeLimit::Sequential;
    return std::make_unique<SemenovScheme>(slopeScale, variables, start, limit, grid.predictor);
  }
  if (name == "eno3" || name == "weno5") {
    if (slopeScale != 1) throw std::invalid_argument("--slope-scale applies to piecewise linear schemes");
    return std::make_unique<HighOrderScheme>(
        name == "eno3" ? HighOrderKind::Eno3 : HighOrderKind::Weno5, variables, grid.positivity);
  }
  throw std::invalid_argument("Unknown solver.scheme: " + name);
}

/* Переменные реконструкции: ключ TOML или --reconstruction, иначе умолчание схемы.
 * ENO и WENO по умолчанию восстанавливают характеристические переменные (§21.12).
 */
EulerReconstruction reconstructionVariables(const EulerGridConfig& grid,
    std::optional<EulerReconstruction> cli, bool highOrder) {
  std::optional<EulerReconstruction> toml;
  if (grid.reconstruction)
    toml = *grid.reconstruction == "conservative" ? EulerReconstruction::Conservative
         : *grid.reconstruction == "characteristic" ? EulerReconstruction::Characteristic
         : EulerReconstruction::Primitive;
  if (toml && cli && *toml != *cli)
    throw std::invalid_argument("--reconstruction contradicts solver.reconstruction_variables");
  if (toml) return *toml;
  if (cli) return *cli;
  return highOrder ? EulerReconstruction::Characteristic : EulerReconstruction::Primitive;
}

const char* limiterName(const EulerGridConfig& grid) {
  if (grid.scheme == "godunov") return "none";
  if (grid.scheme == "maccormack") return grid.kappa > 0 ? "pressure_sensor_viscosity" : "none";
  return grid.scheme == "semenov" ? "limit_reconstruction" : "minmod";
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
                  const EulerConfig& c, const std::optional<RiemannSolution>& reference,
                  const MacCormackEuler* macCormack) {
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
  if (macCormack) {
    out << ',';
    if (step > 0) out << macCormack->minPredictorPressure();
  }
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
  const bool maccormack = grid.scheme == "maccormack";
  const CartesianMesh<1> mesh({c.xMin}, {(c.xMax - c.xMin) / grid.cells},
                              {grid.cells});
  const auto boundary = grid.boundary == "periodic" ? EulerBoundary::Periodic
      : grid.boundary == "reflective" ? EulerBoundary::Reflective : EulerBoundary::Transmissive;
  const bool highOrder = grid.scheme == "eno3" || grid.scheme == "weno5";
  const auto variables = reconstructionVariables(grid, options.reconstruction, highOrder);
  if (maccormack && options.reconstruction)
    throw std::invalid_argument("--reconstruction does not apply to maccormack");
  if (maccormack && options.slopeScale != 1)
    throw std::invalid_argument("--slope-scale does not apply to maccormack");
  std::unique_ptr<SpatialOperator<1>> spatial;
  const HighOrderScheme* highOrderScheme = nullptr;
  const MacCormackEuler* macCormack = nullptr;
  std::optional<std::uint64_t> physicalPerFace;
  if (maccormack) {
    auto op = std::make_unique<MacCormackEuler>(mesh, c.gamma, grid.cfl, grid.kappa,
                                                grid.alternate, boundary);
    macCormack = op.get();
    spatial = std::move(op);
  } else {
    auto flux = makeRiemannFlux(grid.flux, c.gamma, c.exact);
    physicalPerFace = flux->physicalFluxesPerSolve();
    auto scheme = makeScheme(grid, options.slopeScale, variables);
    highOrderScheme = dynamic_cast<const HighOrderScheme*>(scheme.get());
    spatial = std::make_unique<FiniteVolume>(
        mesh, std::move(flux), grid.cfl, std::move(scheme), boundary);
  }
  // После передачи оператора решателю читаем его счётчики через эту ссылку.
  const auto& diagnostics = dynamic_cast<const EulerDiagnostics&>(*spatial);
  auto initial = c.entropyWave ? entropyState(mesh, c.tStart, c.gamma)
      : RiemannProblem1D(c.left, c.right, c.discontinuity, c.gamma).initialState(mesh, c.tStart);
  const bool rk3 = grid.time == "rk3";
  std::unique_ptr<TimeIntegrator<1>> integrator;
  if (rk3) integrator = std::make_unique<SspRungeKutta3<1>>();
  else integrator = std::make_unique<ExplicitEuler<1>>();
  ExplicitSolver<1> solver(std::move(initial), std::move(spatial), std::move(integrator),
                           std::numeric_limits<double>::max());

  // Правая часть вычисляется один раз за шаг Эйлера и трижды за шаг РК-3.
  const std::uint64_t stages = rk3 ? 3 : 1;
  const std::uint64_t riemannPerStep = maccormack ? 0 : stages * (static_cast<std::uint64_t>(grid.cells)
      + (boundary == EulerBoundary::Periodic ? 0 : 1));
  const bool predictor = grid.scheme == "godunov_kolgan_rodionov"
      || (grid.scheme == "semenov" && grid.predictor);
  const std::uint64_t predictorFluxes = predictor
      ? 2 * static_cast<std::uint64_t>(grid.cells) : 0;
  std::optional<std::uint64_t> fluxesPerStep;
  if (macCormack)
    fluxesPerStep = macCormack->fluxesPerStep();
  else if (physicalPerFace)
    fluxesPerStep = riemannPerStep * *physicalPerFace + predictorFluxes;
  auto expectedPhysicalFluxes = [&]() -> std::optional<std::uint64_t> {
    if (fluxesPerStep) return *fluxesPerStep * solver.acceptedSteps();
    return std::nullopt;
  };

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
         << "scheme=" << grid.scheme << "\nflux=" << grid.flux << "\nlimiter=" << limiterName(grid)
         << "\nreconstruction=" << (grid.scheme == "godunov" ? "constant" : maccormack ? "none" :
             std::string(reconstructionName(variables)) + (grid.scheme == "eno3" ? "_eno3"
                 : grid.scheme == "weno5" ? "_weno5" : "_linear"))
         << "\ncells=" << grid.cells << "\ncfl=" << grid.cfl << "\nboundary=" << grid.boundary
         << "\nx_min=" << c.xMin << "\nx_max=" << c.xMax
         << "\ngamma=" << c.gamma << "\nt_start=" << c.tStart << "\nt_end=" << c.tEnd
         << "\nslope_scale=" << options.slopeScale
         << "\nreconstruction_variables=" << (grid.scheme == "godunov" || maccormack ? "none"
                                                                         : reconstructionName(variables))
         << "\ntime_integrator=" << grid.time << "\nghost_cells=" << diagnostics.ghostCells()
         << "\ntiming_includes_history=" << options.history << '\n';
    if (highOrder) meta << "positivity=" << grid.positivity << '\n';
    if (maccormack) meta << "kappa=" << grid.kappa << "\nalternate=" << grid.alternate << '\n';
    if (grid.scheme == "semenov")
      meta << "slope_start=" << grid.start << "\nslope_limit=" << grid.limit
           << "\npredictor=" << grid.predictor << '\n';
  }
  if (options.history) {
    history.exceptions(std::ios::failbit | std::ios::badbit);
    history.open(c.output->directory / "history.csv");
    history << std::setprecision(17)
            << "step,time,tv_density,tv_velocity,tv_pressure,tv_internal_energy,tv_entropy,"
            << "min_density,min_pressure,max_u_deviation,max_p_deviation,center_e,center_s,shock_cells,"
            << "shock_density_amplitude,shock_velocity_amplitude,shock_pressure_amplitude,"
            << "shock_energy_amplitude,shock_entropy_amplitude";
    if (macCormack) history << ",min_predictor_pressure";
    history << '\n';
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
    const auto expectedFluxes = expectedPhysicalFluxes();
    if (writer)
      meta << "status=" << status << "\nfinal_time=" << solver.state().time()
           << "\nreplacements=" << diagnostics.replacements() << "\nsnapshots=" << writer->snapshots()
           << "\naccepted_steps=" << solver.acceptedSteps()
           << "\nriemann_solves=" << diagnostics.riemannSolves()
           << "\nphysical_flux_evaluations=" << diagnostics.physicalFluxEvaluations()
           << "\nexpected_riemann_solves=" << riemannPerStep * solver.acceptedSteps()
           << "\nexpected_physical_flux_evaluations="
           << (expectedFluxes ? std::to_string(*expectedFluxes) : "variable")
           << '\n';
    if (writer && grid.scheme == "semenov")
      meta << "limit_reconstructions=" << diagnostics.reconstructions()
           << "\nlimit_passes_max=" << diagnostics.maxPasses() << "\nlimit_passes_mean="
           << (diagnostics.reconstructions()
                   ? static_cast<double>(diagnostics.totalPasses()) / diagnostics.reconstructions()
                   : 0.0)
           << '\n';
    // Время этапов правой части за весь расчёт: реконструкция, характеристики, Риман.
    if (writer)
      meta << "reconstruction_seconds=" << diagnostics.reconstructionSeconds()
           << "\ncharacteristic_seconds=" << diagnostics.characteristicSeconds()
           << "\nriemann_seconds=" << diagnostics.riemannSeconds() << '\n';
    if (writer && highOrderScheme) {
      if (!highOrderScheme->faceWeights().empty()) {
        meta << "contact_weights=";
        for (const auto& w : highOrderScheme->faceWeights())
          meta << w[0] << ' ' << w[1] << ' ' << w[2] << ' ';
        meta << '\n';
      }
      meta << "positivity_fixes=" << highOrderScheme->positivityFixes() << '\n';
      if (grid.scheme == "eno3") {
        const auto& s = highOrderScheme->stencils();
        meta << "eno_stencil_s0=" << s[0] << "\neno_stencil_s1=" << s[1]
             << "\neno_stencil_s2=" << s[2] << '\n';
      }
    }
    if (writer && macCormack)
      meta << "viscosity_saturated_faces=" << macCormack->saturatedFaces() << '\n';
    if (writer) meta << std::flush;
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
        writeHistory(history,layer,step,c,historyReference,macCormack);
        if ((step > 0 && step <= 16 && (step & (step-1)) == 0) || layer.time() >= nextSave) {
          saveLayer(layer);
          nextSave = layer.time() + (c.tEnd-c.tStart)/20;
        }
      };
    }
    integrationSeconds = timing::measure(writer ? &meta : nullptr, [&] {
      solver.run(c.tEnd, observer);
    }, &integrationSeconds);
    if (writer) {
      saveLayer(solver.state());
      meta << "integration_seconds=" << integrationSeconds << '\n';
    }
  } catch (const std::exception& e) {
    std::ostringstream message;
    message << std::setprecision(17)
            << "finite-volume run after t=" << solver.state().time() << ": "
            << e.what();
    if (writer) {
      if (integrationSeconds > 0) meta << "integration_seconds=" << integrationSeconds << '\n';
      meta << "error=" << message.str() << '\n';
    }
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
          riemannPerStep * solver.acceptedSteps(), expectedPhysicalFluxes()};
}
