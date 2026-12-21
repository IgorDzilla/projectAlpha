#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/methods/fluxes/GodunovFlux.hpp"

#include <algorithm>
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
  // Индексы 1..n — физические ячейки, 0 и n+1 — фиктивные.
  // Консервативные U из State временно переводим в (rho,u,p).
  std::vector<EulerPrimitiveState> padded(n + 2);
  for (std::size_t i = 0; i < n; ++i)
    padded[i+1] = gas_.toPrimitive(eulerCell(state, i));
  // Периодическая граница берёт противоположный край, свободная — ближайший.
  const bool periodic = boundary_ == EulerBoundary::Periodic;
  padded[0] = padded[periodic ? n : 1];
  padded[n+1] = padded[periodic ? 1 : n];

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
}
