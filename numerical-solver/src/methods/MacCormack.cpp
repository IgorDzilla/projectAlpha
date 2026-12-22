#include "numerics/methods/MacCormackStages.hpp"
#include "numerics/methods/MacCormack.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <vector>

namespace {
using Vec = std::array<double, 3>;

Vec toVec(const EulerConservativeState& q) { return {q.density, q.momentum, q.energy}; }
Vec toVec(const EulerFlux& f) { return {f.mass, f.momentum, f.energy}; }

std::string at(const char* what, std::size_t id, double time) {
  std::ostringstream out;
  out.precision(17);
  out << what << ' ' << id << " at t=" << time << ": ";
  return out.str();
}
}  // namespace

MacCormackEuler::MacCormackEuler(const CartesianMesh<1>& mesh, double gamma, double cfl,
                                 double kappa, bool alternate, EulerBoundary boundary)
    : mesh_(mesh), gas_(gamma), cfl_(cfl), kappa_(kappa), alternate_(alternate),
      boundary_(boundary) {
  if (!std::isfinite(cfl) || cfl <= 0 || cfl > 1)
    throw std::invalid_argument("MacCormack requires CFL in (0,1]");
  if (!std::isfinite(kappa) || kappa < 0)
    throw std::invalid_argument("MacCormack viscosity kappa must be non-negative");
  if (mesh.cellCount() < 2) throw std::invalid_argument("MacCormack requires at least two cells");
}

void MacCormackEuler::validate(const State<1>& state) const {
  validateEulerLayout(state);
  if (&state.mesh() != &mesh_)
    throw std::invalid_argument("MacCormack state belongs to another mesh");
  for (std::size_t i = 0; i < mesh_.cellCount(); ++i) {
    try { gas_.toPrimitive(eulerCell(state, i)); }
    catch (const std::exception& e) {
      const auto q = eulerCell(state, i);
      std::ostringstream message;
      message.precision(17);
      message << at("cell", i, state.time()) << e.what() << ", rho=" << q.density;
      if (q.density > 0) {
        const double v = q.momentum / q.density;
        message << ", p=" << (gas_.gamma() - 1) * (q.energy - .5 * q.momentum * v);
      }
      throw std::runtime_error(message.str());
    }
  }
}

// Условие Куранта (23.8) по наибольшей скорости |u| + c.
double MacCormackEuler::maxExplicitEulerStep(const State<1>& state) const {
  validate(state);
  double speed = 0;
  for (std::size_t i = 0; i < mesh_.cellCount(); ++i) {
    const auto w = gas_.toPrimitive(eulerCell(state, i));
    speed = std::max(speed, std::abs(w.velocity) + gas_.soundSpeed(w));
  }
  const double dt = cfl_ * mesh_.step()[0] / speed;
  if (!std::isfinite(dt) || dt <= 0) throw std::runtime_error("CFL time step cannot be represented");
  return dt;
}

void MacCormackEuler::evaluate(const State<1>&, State<1>::Fields&) const {
  throw std::logic_error("MacCormack step requires evaluateForStep with dt");
}

/* Один шаг (23.11) с вязкостью (23.18) в виде (U^{n+1} - U^n)/dt.
 * Индексы 2..n+1 массивов — физические ячейки, по две фиктивные с каждого края.
 */
// CHECK: MACCORMACK_STEP
void MacCormackEuler::evaluateForStep(const State<1>& state, double dt,
                                      State<1>::Fields& rates) const {
  validate(state);
  if (!(dt > 0) || !std::isfinite(dt)) throw std::invalid_argument("MacCormack requires dt > 0");
  const auto n = mesh_.cellCount();
  constexpr std::size_t g = 2;
  const double dx = mesh_.step()[0], r = dt / dx;
  std::vector<EulerPrimitiveState> w(n + 2 * g);
  for (std::size_t i = 0; i < n; ++i) w[i+g] = gas_.toPrimitive(eulerCell(state, i));
  for (std::size_t k = 0; k < g; ++k) {
    switch (boundary_) {
      case EulerBoundary::Periodic:
        w[g-1-k] = w[n+g-1-k];
        w[n+g+k] = w[g+k];
        break;
      case EulerBoundary::Reflective:
        w[g-1-k] = mirrored(w[g+k]);
        w[n+g+k] = mirrored(w[n+g-1-k]);
        break;
      case EulerBoundary::Transmissive:
        w[g-1-k] = w[g];
        w[n+g+k] = w[n+g-1];
        break;
    }
  }
  const auto size = w.size();
  std::vector<Vec> u(size), f(size);
  for (std::size_t k = 0; k < size; ++k) {
    u[k] = toVec(gas_.toConservative(w[k]));
    f[k] = toVec(gas_.physicalFlux(w[k]));
  }
  // Предиктор вперёд и корректор назад; при чередовании на нечётных шагах наоборот.
  const bool forward = maccormack::forward(alternate_, steps_);
  // Поток на грани k+1/2 по (23.16): ½[F(U_{k+1}) + F(U*_k)] или зеркально ½[F(U_k) + F(U*_{k+1})].
  std::vector<Vec> face(n + 1);
  minPredictorPressure_ = std::numeric_limits<double>::infinity();
  for (std::size_t j = 0; j <= n; ++j) {
    const auto k = j + g - 1;
    const auto predicted = forward ? k : k + 1;
    const auto a = forward ? predicted : predicted - 1, b = a + 1;
    EulerConservativeState star{u[predicted][0] - r * (f[b][0] - f[a][0]),
                                u[predicted][1] - r * (f[b][1] - f[a][1]),
                                u[predicted][2] - r * (f[b][2] - f[a][2])};
    // U* — промежуточная величина: отрицательные давление и плотность в ней допустимы (Торо-2, 3),
    // физическую допустимость проверяет только слой n+1.
    if (star.density == 0 || !std::isfinite(star.density) || !std::isfinite(star.momentum) ||
        !std::isfinite(star.energy))
      throw std::runtime_error(at("predictor cell", predicted - g, state.time()) +
                               "predicted state is not finite");
    const double v = star.momentum / star.density;
    const double p = (gas_.gamma() - 1) * (star.energy - 0.5 * star.momentum * v);
    if (predicted >= g && predicted < g + n)
      minPredictorPressure_ = std::min(minPredictorPressure_, p);
    const Vec fstar{star.momentum, star.momentum * v + p, v * (star.energy + p)};
    ++predictedFluxes_;
    const auto& node = forward ? f[k+1] : f[k];
    for (std::size_t m = 0; m < 3; ++m) face[j][m] = 0.5 * (node[m] + fstar[m]);
  }
  // Датчик давления (23.17) и вязкий поток d_{k+1/2} = eps (U_{k+1} - U_k) (23.18).
  // В форме потока он входит как -(dx/dt) d, поэтому консервативность сохраняется.
  // CHECK: MACCORMACK_VISC
  if (kappa_ > 0) {
    const auto sensor = [&](std::size_t k) {
      const double a = w[k-1].pressure, b = w[k].pressure, c = w[k+1].pressure;
      return std::abs(c - 2 * b + a) / (c + 2 * b + a);
    };
    for (std::size_t j = 0; j <= n; ++j) {
      const auto k = j + g - 1;
      const double raw = kappa_ * std::max(sensor(k), sensor(k + 1));
      const double eps = std::min(raw, 0.25);
      if (raw >= 0.25) ++saturated_;
      for (std::size_t m = 0; m < 3; ++m) face[j][m] -= eps * (u[k+1][m] - u[k][m]) / r;
    }
  }
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t m = 0; m < 3; ++m) rates[m][i] = (face[i][m] - face[i+1][m]) / dx;
  state.validateFields(rates);
}
