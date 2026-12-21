#pragma once

#include "../core/BoundaryCondition.hpp"
#include "../core/State.hpp"
#include "../models/WaveEquation.hpp"

#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>

class WaveProblem1D {
public:
  using InitialValue = std::function<double(double)>;

  /*
   * Сохраняет функции начального смещения и скорости.
   */
  WaveProblem1D(InitialValue position, InitialValue velocity)
      : position_(std::move(position)), velocity_(std::move(velocity)) {
    if (!position_ || !velocity_)
      throw std::invalid_argument("Wave initial position and velocity are required");
  }

  /* Создаёт три узловых поля в начальный момент.
   * previous_position вычисляется из начальных скорости и ускорения, чтобы
   * CentralWaveStepper мог сделать первый трёхслойный шаг.
   */
  State<1> initialState(const CartesianMesh<1>& mesh, const WaveEquation1D& model,
                        const DirichletBoundary1D& boundary, double time,
                        double dt, bool checkCompatibility) const {
    State<1> state(mesh, {"position", "velocity", "previous_position"},
                   time, FieldLocation::Node);
    auto& u = state.component(0);
    auto& v = state.component(1);
    auto& previous = state.component(2);
    for (std::size_t i = 0; i < u.size(); ++i) {
      const double x = mesh.nodePosition(i)[0];
      u[i] = position_(x);
      v[i] = velocity_(x);
    }
    Field<double, 1> prescribed = u;
    boundary.apply(prescribed, time);
    if (checkCompatibility) {
      for (const std::size_t i : {std::size_t{0}, u.size() - 1})
        if (std::abs(u[i] - prescribed[i]) >
            1e-8 * (1.0 + std::abs(prescribed[i])))
          throw std::invalid_argument(
              "[initials.position] values disagree with Dirichlet boundaries at t_0");
    }
    u[0] = prescribed[0];
    u[u.size() - 1] = prescribed[prescribed.size() - 1];
    const double dx = mesh.step()[0];
    previous[0] = u[0] - dt * v[0];
    previous[u.size() - 1] = u[u.size() - 1] - dt * v[u.size() - 1];
    for (std::size_t i = 1; i + 1 < u.size(); ++i) {
      const double lap = u[i - 1] - 2.0 * u[i] + u[i + 1];
      previous[i] = u[i] - dt * v[i] +
                    0.5 * dt * dt * model.acceleration(lap, dx);
    }
    state.validate();
    return state;
  }

private:
  InitialValue position_;
  InitialValue velocity_;
};
