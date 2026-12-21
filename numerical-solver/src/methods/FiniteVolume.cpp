#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/methods/fluxes/GodunovFlux.hpp"

#include <algorithm>
#include <chrono>
#include <sstream>

namespace {
/*
 * Добавляет номер ячейки или грани и время к ошибке вычисления.
 */
std::string context(const char* what, std::size_t id, double time) {
  std::ostringstream out;
  out.precision(17);
  out << what << ' ' << id << " at t=" << time << ": ";
  return out.str();
}
}

/*
 * Связывает сетку, газ, граничные условия, реконструкцию и точный поток.
 */
FiniteVolume::FiniteVolume(const CartesianMesh<1>& mesh, double gamma,
                         double cfl, ExactRiemannOptions options,
                         std::unique_ptr<EulerFaceScheme> scheme, EulerBoundary boundary)
    : FiniteVolume(mesh, std::make_unique<GodunovFlux>(gamma, options), cfl,
                   std::move(scheme), boundary) {}

FiniteVolume::FiniteVolume(const CartesianMesh<1>& mesh, std::unique_ptr<RiemannFlux> flux,
                           double cfl, std::unique_ptr<EulerFaceScheme> scheme,
                           EulerBoundary boundary)
    : mesh_(mesh), gas_(flux ? flux->gamma() : throw std::invalid_argument("Missing Riemann flux")),
      flux_(std::move(flux)), cfl_(cfl),
      scheme_(std::move(scheme)), boundary_(boundary) {
  if (!scheme_) throw std::invalid_argument("Missing Euler face scheme");
  if (!std::isfinite(cfl_) || cfl_ <= 0.0)
    throw std::invalid_argument("CFL must be positive and finite");
}

/*
 * Проверяет размещение U на той же сетке и физику каждой ячейки.
 */
void FiniteVolume::validate(const State<1>& state) const {
  validateEulerLayout(state);
  if (&state.mesh() != &mesh_)
    throw std::invalid_argument("FiniteVolume state belongs to another mesh");
  for (std::size_t i = 0; i < mesh_.cellCount(); ++i) {
    try { gas_.toPrimitive(eulerCell(state, i)); }
    catch (const std::exception& e) {
      throw std::runtime_error(context("cell", i, state.time()) + e.what());
    }
  }
}

/*
 * Возвращает допустимый шаг из заданного CFL и максимального |u|+a.
 */
// CHECK: CFL_DT
double FiniteVolume::maxExplicitEulerStep(const State<1>& state) const {
  validate(state);
  // Оценка для выбора dt: берём наибольшую по ячейкам скорость |u|+a
  // и умножаем время dx/maxSpeed на заданный в конфиге коэффициент CFL.
  double maxSpeed = 0;
  for (std::size_t i = 0; i < mesh_.cellCount(); ++i) {
    const auto w = gas_.toPrimitive(eulerCell(state, i));
    maxSpeed = std::max(maxSpeed, std::abs(w.velocity) + gas_.soundSpeed(w));
  }
  const double dt = cfl_ * (mesh_.step()[0] / maxSpeed);
  if (!std::isfinite(dt) || dt <= 0.0)
    throw std::runtime_error("CFL time step cannot be represented");
  return dt;
}

/*
 * Вычисляет мгновенную правую часть без прогноза на конечный dt.
 */
void FiniteVolume::evaluate(const State<1>& state, State<1>::Fields& rates) const {
  // Мгновенная пространственная производная на текущем слое.
  evaluateForStep(state, 0, rates);
}

/* Заполняет dU/dt разностями потоков на гранях всех ячеек.
 * dt влияет на предиктор схемы Колгана–Родионова; входной State не меняется.
 */
// CHECK: GODUNOV_STEP
void FiniteVolume::evaluateForStep(const State<1>& state, double dt, State<1>::Fields& rates) const {
  validate(state);
  if (rates.size() != 3)
    throw std::invalid_argument("Euler rates require three fields");
  for (const auto& rate : rates)
    if (&rate.mesh() != &mesh_ || rate.location() != FieldLocation::CellAverage ||
        rate.size() != mesh_.cellCount())
      throw std::invalid_argument("Euler rates have incompatible mesh or layout");
  const auto n = mesh_.cellCount();
  const auto g = scheme_->ghosts();
  if (n < g) throw std::invalid_argument("Too few cells for reconstruction stencil");
  // Индексы g..n+g-1 — физические ячейки, по g фиктивных с каждого края.
  // Консервативные U из State временно переводим в (rho,u,p).
  using Clock = std::chrono::steady_clock;
  const auto started = Clock::now();
  std::vector<EulerPrimitiveState> padded(n + 2 * g);
  for (std::size_t i = 0; i < n; ++i)
    padded[i+g] = gas_.toPrimitive(eulerCell(state, i));
  // Периодическая граница берёт противоположный край, свободная — ближайшую ячейку,
  // стенка — зеркальную ячейку с обратной скоростью.
  // CHECK: BOUNDARY
  for (std::size_t k = 0; k < g; ++k) {
    auto& left = padded[g-1-k];
    auto& right = padded[n+g+k];
    switch (boundary_) {
      case EulerBoundary::Periodic:
        left = padded[n+g-1-k];
        right = padded[g+k];
        break;
      case EulerBoundary::Reflective:
        left = mirrored(padded[g+k]);
        right = mirrored(padded[n+g-1-k]);
        break;
      case EulerBoundary::Transmissive:
        left = padded[g];
        right = padded[n+g-1];
        break;
    }
  }

  // Схема подготавливает пару состояний слева/справа от каждой грани.
  // dt передаётся сюда для предиктора Колгана–Родионова.
  EulerFaces states;
  try {
    states = scheme_->prepare(padded, boundary_, gas_, mesh_.step()[0], dt);
  } catch (const std::exception& e) {
    std::ostringstream msg;
    msg.precision(17);
    msg << "step at t=" << state.time() << ": " << e.what();
    throw std::runtime_error(msg.str());
  }
  const auto reconstructed = Clock::now();
  // Граней n+1. RiemannFlux решает локальный разрыв на каждой грани;
  // при периодической границе последняя грань совпадает с первой.
  std::vector<EulerFlux> fluxes(n+1);
  for (std::size_t f = 0; f <= n; ++f) {
    if (f == n && boundary_ == EulerBoundary::Periodic) {
      fluxes[f] = fluxes.front();
      break;
    }
    const auto& pair = states.faces[f];
    try { fluxes[f] = (*flux_)(pair.left, pair.right).flux; }
    catch (const std::exception& e) {
      throw std::runtime_error(context("face", f, state.time()) + e.what());
    }
  }
  const auto solved = Clock::now();
  const double prepareSeconds = std::chrono::duration<double>(reconstructed - started).count();
  characteristicSeconds_ += states.characteristicSeconds;
  reconstructionSeconds_ += prepareSeconds - states.characteristicSeconds;
  riemannSeconds_ += std::chrono::duration<double>(solved - reconstructed).count();
  // Закон сохранения для ячейки: dU_i/dt = (F_left - F_right) / dx.
  for (std::size_t i = 0; i < mesh_.cellCount(); ++i) {
    const auto& a = fluxes[i];
    const auto& b = fluxes[i+1];
    // Одна грань используется обоими соседями с противоположными знаками.
    rates[0][i] = (a.mass - b.mass) / mesh_.step()[0];
    rates[1][i] = (a.momentum - b.momentum) / mesh_.step()[0];
    rates[2][i] = (a.energy - b.energy) / mesh_.step()[0];
  }
  state.validateFields(rates);
  replacements_ += states.replacements;
  ++reconstructions_;
  totalPasses_ += states.passes;
  maxPasses_ = std::max(maxPasses_, states.passes);
}
