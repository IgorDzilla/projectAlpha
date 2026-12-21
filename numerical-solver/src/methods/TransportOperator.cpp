#include "numerics/methods/MacCormackStages.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "numerics/methods/ScalarMacCormack.hpp"
#include "numerics/methods/TransportUpwind.hpp"
#include "numerics/methods/fluxes/TransportFlux.hpp"

TransportOperator1D::TransportOperator1D(const CartesianMesh<1>& mesh,
                                         TransportEquation1D model, double cfl,
                                         TransportScheme scheme,
                                         TVDLimiter limiter,
                                         TransportSlopes slopes,
                                         bool alternate)
    : mesh_(mesh),
      model_(model),
      limit_(cfl * mesh.step()[0] / model.maxSignalSpeed()),
      scheme_(scheme),
      limiter_(limiter),
      slopes_(slopes),
      alternate_(alternate) {
  if (!(cfl > 0 && cfl <= 1) || !(limit_ > 0) || !std::isfinite(limit_))
    throw std::invalid_argument(
        "Transport requires CFL in (0,1] and a finite positive step");
  if (scheme == TransportScheme::Slopes && !(model.speed() > 0))
    throw std::invalid_argument("Slope transport scheme requires positive speed");
  if (mesh.cellCount() < (scheme == TransportScheme::Upwind ? 2u : 3u))
    throw std::invalid_argument("Too few cells for transport stencil");
}

void TransportOperator1D::validate(const State<1>& state) const {
  if (&state.mesh() != &mesh_ ||
      state.location() != FieldLocation::CellAverage ||
      state.componentCount() != 1 || state.names()[0] != "u")
    throw std::invalid_argument(
        "Transport requires cell averages of u on the operator mesh");
  state.validate();
}

double TransportOperator1D::maxExplicitEulerStep(const State<1>& state) const {
  validate(state);
  return limit_;
}

void TransportOperator1D::evaluate(const State<1>& state,
                                   State<1>::Fields& rates) const {
  if (scheme_ != TransportScheme::Upwind)
    throw std::logic_error(
        "This transport scheme requires evaluateForStep with dt");
  evaluateForStep(state, limit_, rates);
}

void TransportOperator1D::evaluateForStep(const State<1>& state, double dt,
                                          State<1>::Fields& rates) const {
  validate(state);
  if (!(dt > 0 && dt <= limit_))
    throw std::invalid_argument("Invalid transport step");
  const auto& u = state.component(0);
  if (rates.size() != 1 || !u.isCompatibleWith(rates[0]))
    throw std::invalid_argument("Incompatible transport rates");
  auto& du = rates[0];
  const auto n = u.size();
  const double dx = mesh_.step()[0], a = model_.speed(), r = a * dt / dx;
  const auto prev = [n](std::size_t i) { return i == 0 ? n - 1 : i - 1; };
  const auto next = [n](std::size_t i) { return i + 1 == n ? 0 : i + 1; };

  if (scheme_ == TransportScheme::MacCormack) {
    std::vector<double> values(n);
    for (std::size_t i = 0; i < n; ++i) values[i] = u[i];
    const auto rates0 = transport::macCormackRates(
        values, [&](double v) { return model_.physicalFlux(v); }, dt, dx,
        maccormack::forward(alternate_, steps_));
    for (std::size_t i = 0; i < n; ++i) du[i] = rates0[i];
  } else if (scheme_ == TransportScheme::Slopes) {
    // (15б.3): u*_{i+1/2} = u_i + (1-C)/2 s_i — среднее части p, прошедшей грань.
    std::vector<double> values(n);
    for (std::size_t i = 0; i < n; ++i) values[i] = u[i];
    const auto s = reconstruction::cellSlopes(values, slopes_.start, slopes_.limit, true);
    ++reconstructions_;
    totalPasses_ += s.passes;
    maxPasses_ = std::max(maxPasses_, s.passes);
    const auto face = [&](std::size_t i) { return u[i] + 0.5 * (1 - r) * s.values[i]; };
    for (std::size_t i = 0; i < n; ++i)
      du[i] = -(a / dx) * (face(i) - face(prev(i)));
  } else if (scheme_ == TransportScheme::TVD) {
    // Один общий поток на периодическом стыке и на каждой внутренней грани.
    auto flux = [&](std::size_t i) {
      return transport::tvdFlux(model_, u[prev(i)], u[i], u[next(i)], r,
                                limiter_);
    };
    const double seam = flux(n - 1);
    double left = seam;
    for (std::size_t i = 0; i < n; ++i) {
      const double right = i + 1 == n ? seam : flux(i);
      du[i] = (left - right) / dx;
      left = right;
    }
  } else {
    // back = U − L, forward = R − U. В схеме Бима — Уорминга previous = L − LL.
    // ExplicitEuler прибавит dt*du. В формулах ниже du = Δu/dt.
    for (std::size_t i = 0; i < n; ++i) {
      const double back = u[i] - u[prev(i)], forward = u[next(i)] - u[i];
      switch (scheme_) {
        case TransportScheme::Upwind:
          du[i] = upwindRate(u[prev(i)], u[i], a, dx);
          break;
        // CHECK: LIN_LF
        case TransportScheme::LaxFriedrichs:
          du[i] = 0.5 * ((forward - back) / dt - (a / dx) * (forward + back));
          break;
        // CHECK: LIN_LW
        case TransportScheme::LaxWendroff:
          du[i] = 0.5 * (a / dx) * (r * (forward - back) - (forward + back));
          break;
        // CHECK: LIN_BW
        case TransportScheme::BeamWarming: {
          const double previous = u[prev(i)] - u[prev(prev(i))];
          du[i] = -(a / dx) * (back + 0.5 * (1 - r) * (back - previous));
          break;
        }
        default:
          throw std::invalid_argument("Unknown transport scheme");
      }
    }
  }
  state.validateFields(rates);
}
