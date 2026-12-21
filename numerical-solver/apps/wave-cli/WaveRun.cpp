#include "WaveRun.hpp"

#include "numerics/core/BoundaryCondition.hpp"
#include "numerics/integrators/CentralWaveStepper.hpp"
#include "numerics/io/WaveCsvResultWriter.hpp"
#include "numerics/methods/CentralDifference.hpp"
#include "numerics/models/WaveEquation.hpp"
#include "numerics/problems/WaveProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace {
using tomlprocessor::SourceFunction;

/*
 * Отклоняет виды источника, которые волновой исполнитель не умеет вычислять.
 */
void requireEvaluable(const SourceFunction& source, const char* section) {
  if (source.source != "constant" && source.source != "function")
    throw std::invalid_argument(std::string("[") + section +
        "] wave-cli supports only constant and function sources");
}

/*
 * Преобразует длину интервала и шаг сетки в проверенное число шагов.
 */
std::size_t countSteps(double length, double step, const char* name) {
  const double count = std::round(length / step);
  if (!std::isfinite(count) || count < 1.0 ||
      count >= static_cast<double>(std::numeric_limits<std::size_t>::max() - 1))
    throw std::invalid_argument(std::string("[grid] too many ") + name + " steps");
  return static_cast<std::size_t>(count);
}

/*
 * Вычисляет источник в точке и отклоняет нечисловой результат.
 */
double checkedValue(const SourceFunction& source, double x, double t) {
  const double value = source.evaluate(x, t);
  if (!std::isfinite(value))
    throw std::runtime_error("Non-finite wave data");
  return value;
}
} // namespace

/* Собирает узловую волновую задачу и доводит её до конечного времени.
 * CentralDifference1D вычисляет ускорение, CentralWaveStepper обновляет три
 * поля состояния, а ExplicitSolver управляет циклом и выводом.
 */
WaveRunResult runWave(const tomlprocessor::Config& config,
                      const std::filesystem::path& outputOverride) {
  if (config.problem.type != "wave_1d" || config.solver.method != "explicit_central")
    throw std::invalid_argument("wave-cli requires wave_1d / explicit_central");
  if (config.boundaries.left.type != "dirichlet" ||
      config.boundaries.right.type != "dirichlet")
    throw std::invalid_argument("wave-cli supports only Dirichlet boundaries");
  requireEvaluable(config.boundaries.left, "boundaries.left");
  requireEvaluable(config.boundaries.right, "boundaries.right");
  requireEvaluable(config.initials.position, "initials.position");
  requireEvaluable(config.initials.velocity, "initials.velocity");

  const double dx = config.grid.dx;
  const double dt = config.grid.dt;
  const std::size_t cells = countSteps(config.domain.x.second - config.domain.x.first, dx, "space");
  const std::size_t steps = countSteps(config.domain.t.second - config.domain.t.first, dt, "time");
  if (cells < 2)
    throw std::invalid_argument("[grid] wave-cli needs at least two spatial cells");
  // Для центральной волновой схемы шаг фиксирован; c*dt/dx <= 1 — её
  // ограничение устойчивости, проверяемое до создания состояния.
  const WaveEquation1D model(config.parameters.values.at("c"));
  if (dt > dx / model.speed())
    throw std::invalid_argument("[solver] explicit_central requires c*dt/dx <= 1");

  const CartesianMesh<1> mesh({config.domain.x.first}, {dx}, {cells});
  const double x0 = config.domain.x.first;
  const double x1 = config.domain.x.second;
  const double t0 = config.domain.t.first;
  const DirichletBoundary1D boundary(
      [&config, x0](double t) { return checkedValue(config.boundaries.left, x0, t); },
      [&config, x1](double t) { return checkedValue(config.boundaries.right, x1, t); });
  const WaveProblem1D problem(
      [&config, t0](double x) { return checkedValue(config.initials.position, x, t0); },
      [&config, t0](double x) { return checkedValue(config.initials.velocity, x, t0); });
  // State хранит узловые position, velocity и previous_position: третий
  // слой нужен трёхслойной формуле в CentralWaveStepper.
  auto initial = problem.initialState(mesh, model, boundary, t0, dt,
                                      config.solver.check_compatibility);

  // ExplicitSolver ведёт время; CentralDifference считает пространственную
  // разность, а CentralWaveStepper обновляет три поля одним шагом dt.
  ExplicitSolver<1> concrete(
      std::move(initial), std::make_unique<CentralDifference1D>(mesh, model, boundary),
      std::make_unique<CentralWaveStepper>(dt), dt);
  Solver<1>& solver = concrete;

  std::unique_ptr<WaveCsvResultWriter> writer;
  if (config.output || !outputOverride.empty()) {
    if (!config.output)
      throw std::invalid_argument("[output] is required with --output-dir");
    const auto directory = outputOverride.empty() ? std::filesystem::path(config.output->directory)
        : std::filesystem::absolute(outputOverride).lexically_normal();
    writer = std::make_unique<WaveCsvResultWriter>(directory, config.output->fields);
  }
  const std::size_t saveEvery = config.output
      ? static_cast<std::size_t>(config.output->save_every) : 1;
  // Как и у газа, observer получает только принятые состояния для CSV.
  solver.run(config.domain.t.second,
      [&](const State<1>& state) { if (writer) writer->write(state); },
      {saveEvery, steps + 1});
  return {solver.state().time(), steps, writer ? writer->snapshots() : 0};
}
