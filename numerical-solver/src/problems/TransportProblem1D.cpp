#include "numerics/problems/TransportProblem1D.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "numerics/core/GaussLegendre16.hpp"

namespace {
constexpr double pi = 3.14159265358979323846;
}

TransportProblem1D::TransportProblem1D(InitialValue initial,
                                       std::vector<double> breaks)
    : initial_(std::move(initial)), breaks_(std::move(breaks)) {
  if (!initial_) throw std::invalid_argument("Missing initial profile");
  for (double x : breaks_)
    if (!std::isfinite(x))
      throw std::invalid_argument("Invalid profile breakpoint");
}

TransportProblem1D TransportProblem1D::sine() {
  return TransportProblem1D([](double x) { return std::sin(2 * pi * x); });
}

TransportProblem1D TransportProblem1D::composite() {
  return TransportProblem1D(
      [](double x) {
        if (0.1 < x && x < 0.3) return 1.0;
        if (0.45 < x && x < 0.95) {
          const double s = std::sin(2 * pi * (x - 0.45));
          return s * s;
        }
        return 0.0;
      },
      {0.1, 0.3, 0.45, 0.95});
}

State<1> TransportProblem1D::initialState(const CartesianMesh<1>& mesh,
                                          double time) const {
  State<1> state(mesh, {"u"}, time);
  state.component(0) = averages(mesh, 0);
  return state;
}

Field<double, 1> TransportProblem1D::exactAverage(
    const CartesianMesh<1>& mesh, const TransportEquation1D& model,
    double elapsed) const {
  const double shift = model.speed() * elapsed;
  if (!std::isfinite(shift) || elapsed < 0)
    throw std::invalid_argument("Invalid transport elapsed time");
  return averages(mesh, shift);
}

Field<double, 1> TransportProblem1D::averages(const CartesianMesh<1>& mesh,
                                              double shift) const {
  Field<double, 1> result(mesh);
  const double origin = mesh.origin()[0],
               length = mesh.step()[0] * result.size();
  shift = std::fmod(shift, length);
  const auto wrap = [=](double x) {
    return x - length * std::floor((x - origin) / length);
  };
  // Шов и точки смены формулы движутся вместе с профилем.
  std::vector<double> cuts{origin + shift};
  for (double x : breaks_) cuts.push_back(wrap(x + shift));
  std::sort(cuts.begin(), cuts.end());
  for (std::size_t i = 0; i < result.size(); ++i) {
    const double a = mesh.faceCoordinate(0, i),
                 b = mesh.faceCoordinate(0, i + 1);
    double start = a, integral = 0;
    auto integrate = [&](double end) {
      const double half = (end - start) / 2, mid = start + half;
      double sum = 0;
      for (std::size_t k = 0; k < gauss16::nodes.size(); ++k) {
        const double offset = half * gauss16::nodes[k];
        sum += gauss16::weights[k] * (initial_(wrap(mid - offset - shift)) +
                                      initial_(wrap(mid + offset - shift)));
      }
      integral += half * sum;
      start = end;
    };
    for (double x : cuts)
      if (start < x && x < b) integrate(x);
    integrate(b);
    result[i] = integral / (b - a);
    if (!std::isfinite(result[i]))
      throw std::invalid_argument("Non-finite transport average");
  }
  return result;
}
