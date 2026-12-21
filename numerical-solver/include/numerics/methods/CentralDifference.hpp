#pragma once

#include "SpatialOperator.hpp"
#include "../core/BoundaryCondition.hpp"
#include "../models/WaveEquation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Узловая центральная разность для u_tt = c^2 u_xx.
class CentralDifference1D final : public SpatialOperator<1> {
public:
  /*
   * Связывает узловую сетку, скорость волны и условия Дирихле.
   */
  CentralDifference1D(const CartesianMesh<1>& mesh, WaveEquation1D model,
                      DirichletBoundary1D boundary)
      : mesh_(&mesh), model_(model), boundary_(std::move(boundary)) {
    if (mesh.shape()[0] < 2)
      throw std::invalid_argument("Wave mesh needs at least two cells");
  }

  /*
   * Проверяет три узловых поля и соблюдение граничных значений.
   */
  void validate(const State<1>& state) const override {
    if (&state.mesh() != mesh_ || state.location() != FieldLocation::Node ||
        state.names() != std::vector<std::string>{"position", "velocity", "previous_position"})
      throw std::invalid_argument("Wave state needs nodal position, velocity and previous_position");
    Field<double, 1> expected = state.component(0);
    boundary_.apply(expected, state.time());
    const auto& actual = state.component(0);
    for (const std::size_t i : {std::size_t{0}, actual.size() - 1})
      if (std::abs(actual[i] - expected[i]) > 1e-8 * (1.0 + std::abs(expected[i])))
        throw std::invalid_argument("Wave position disagrees with Dirichlet boundary");
  }

  /*
   * Заполняет скорость и ускорение по центральной пространственной разности.
   */
  void evaluate(const State<1>& state, State<1>::Fields& rates) const override {
    validate(state);
    state.validateFields(rates);
    rates[0].fill(0.0);
    rates[1].fill(0.0);
    rates[2].fill(0.0);
    const auto& u = state.component(0);
    const auto& v = state.component(1);
    const double dx = mesh_->step()[0];
    for (std::size_t i = 1; i + 1 < u.size(); ++i) {
      rates[0][i] = v[i];
      rates[1][i] = model_.acceleration(u[i - 1] - 2.0 * u[i] + u[i + 1], dx);
    }
  }

  /*
   * Отклоняет неподходящий интегратор ExplicitEuler для волнового State.
   */
  double maxExplicitEulerStep(const State<1>&) const override {
    throw std::logic_error("Use CentralWaveStepper for the wave equation");
  }

  /*
   * Возвращает устойчивый волновой предел dt=dx/c.
   */
  double waveStepLimit() const noexcept { return mesh_->step()[0] / model_.speed(); }
  /*
   * Устанавливает смещение в крайних узлах нового слоя.
   */
  void applyBoundary(Field<double, 1>& position, double time) const {
    boundary_.apply(position, time);
  }

private:
  const CartesianMesh<1>* mesh_;
  WaveEquation1D model_;
  DirichletBoundary1D boundary_;
};
