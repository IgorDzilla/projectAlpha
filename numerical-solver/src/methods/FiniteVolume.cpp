#include "numerics/methods/FiniteVolume.hpp"

#include <algorithm>
#include <sstream>

namespace {
std::string context(const char* what, std::size_t id, double time) {
  std::ostringstream out;
  out.precision(17);
  out << what << ' ' << id << " at t=" << time << ": ";
  return out.str();
}
}

FiniteVolume::FiniteVolume(const CartesianMesh<1>& mesh, double gamma,
                         double cfl, ExactRiemannOptions options,
                         std::unique_ptr<EulerFaceScheme> scheme, EulerBoundary boundary)
    : mesh_(mesh), gas_(gamma), flux_(gamma, options), cfl_(cfl),
      scheme_(std::move(scheme)), boundary_(boundary) {
  if (!scheme_) throw std::invalid_argument("Missing Euler face scheme");
  if (!std::isfinite(cfl_) || cfl_ <= 0.0)
    throw std::invalid_argument("CFL must be positive and finite");
}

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

double FiniteVolume::maxExplicitEulerStep(const State<1>& state) const {
  validate(state);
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

void FiniteVolume::evaluate(const State<1>& state, State<1>::Fields& rates) const {
  // Мгновенная пространственная производная на текущем слое.
  evaluateForStep(state, 0, rates);
}

void FiniteVolume::evaluateForStep(const State<1>& state, double dt, State<1>::Fields& rates) const {
  validate(state);
  if (rates.size() != 3)
    throw std::invalid_argument("Euler rates require three fields");
  for (const auto& rate : rates)
    if (&rate.mesh() != &mesh_ || rate.location() != FieldLocation::CellAverage ||
        rate.size() != mesh_.cellCount())
      throw std::invalid_argument("Euler rates have incompatible mesh or layout");
  const auto n = mesh_.cellCount();
  std::vector<EulerPrimitiveState> padded(n + 4);
  for (std::size_t i = 0; i < n; ++i)
    padded[i+2] = gas_.toPrimitive(eulerCell(state, i));
  for (std::size_t layer = 0; layer < 2; ++layer) {
    const auto offset = layer % n;  // Также работает на сетке из одной ячейки.
    const bool periodic = boundary_ == EulerBoundary::Periodic;
    const auto leftSource = periodic ? n - 1 - offset : 0;
    const auto rightSource = periodic ? offset : n - 1;
    padded[1 - layer] = padded[2 + leftSource];
    padded[n + 2 + layer] = padded[2 + rightSource];
  }

  EulerFaces states;
  try {
    states = scheme_->prepare(padded, boundary_, gas_, mesh_.step()[0], dt);
  } catch (const std::exception& e) {
    std::ostringstream msg;
    msg.precision(17);
    msg << "step at t=" << state.time() << ": " << e.what();
    throw std::runtime_error(msg.str());
  }
  std::vector<EulerFlux> fluxes(n+1);
  for (std::size_t f = 0; f <= n; ++f) {
    if (f == n && boundary_ == EulerBoundary::Periodic) {
      fluxes[f] = fluxes.front();
      break;
    }
    const auto& pair = states.faces[f];
    try { fluxes[f] = flux_(pair.left, pair.right).flux; }
    catch (const std::exception& e) {
      throw std::runtime_error(context("face", f, state.time()) + e.what());
    }
  }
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
