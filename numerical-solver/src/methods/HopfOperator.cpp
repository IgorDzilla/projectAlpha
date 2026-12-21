#include "numerics/methods/MacCormackStages.hpp"
#include "numerics/methods/HopfOperator.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "numerics/methods/ScalarMacCormack.hpp"

HopfOperator1D::HopfOperator1D(const CartesianMesh<1>& mesh, double cfl, HopfScheme scheme,
                               bool alternate)
    : mesh_(mesh), cfl_(cfl), scheme_(scheme), alternate_(alternate) {
  if (!(cfl > 0 && cfl <= 1)) throw std::invalid_argument("Hopf requires CFL in (0,1]");
  if (mesh.cellCount() < 3) throw std::invalid_argument("Too few cells for Hopf stencil");
}

void HopfOperator1D::validate(const State<1>& state) const {
  if (&state.mesh() != &mesh_ || state.componentCount() != 1 || state.names()[0] != "u")
    throw std::invalid_argument("Hopf requires u on the operator mesh");
  state.validate();
}

double HopfOperator1D::maxExplicitEulerStep(const State<1>& state) const {
  validate(state);
  double speed = 0;
  const auto& u = state.component(0);
  for (std::size_t i = 0; i < u.size(); ++i) speed = std::max(speed, std::abs(u[i]));
  const double dt = cfl_ * mesh_.step()[0] / speed;
  if (!std::isfinite(dt) || dt <= 0) throw std::runtime_error("Hopf time step cannot be represented");
  return dt;
}

void HopfOperator1D::evaluate(const State<1>&, State<1>::Fields&) const {
  throw std::logic_error("Hopf step requires evaluateForStep with dt");
}

void HopfOperator1D::evaluateForStep(const State<1>& state, double dt,
                                     State<1>::Fields& rates) const {
  validate(state);
  const auto& field = state.component(0);
  const auto n = field.size();
  const double dx = mesh_.step()[0];
  std::vector<double> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = field[i];
  const auto f = [](double v) { return 0.5 * v * v; };
  std::vector<double> du(n);
  if (scheme_ == HopfScheme::MacCormack) {
    du = transport::macCormackRates(u, f, dt, dx, maccormack::forward(alternate_, steps_));
  } else {
    // «Уголок»: поток на грани берётся из ячейки против направления f'(u) = u.
    std::vector<double> face(n);
    for (std::size_t i = 0; i < n; ++i) {
      const auto j = i + 1 == n ? 0 : i + 1;
      face[i] = u[i] + u[j] >= 0 ? f(u[i]) : f(u[j]);
    }
    for (std::size_t i = 0; i < n; ++i) du[i] = (face[i == 0 ? n - 1 : i - 1] - face[i]) / dx;
  }
  for (std::size_t i = 0; i < n; ++i) rates[0][i] = du[i];
  state.validateFields(rates);
}
