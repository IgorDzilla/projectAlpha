#pragma once

#include "TimeIntegrator.hpp"
#include "../methods/CentralDifference.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

// Трёхслойная схема: предыдущий слой хранится третьим полем State.
class CentralWaveStepper final : public TimeIntegrator<1> {
public:
  explicit CentralWaveStepper(double fixedStep) : fixedStep_(fixedStep) {
    if (!std::isfinite(fixedStep_) || fixedStep_ <= 0.0)
      throw std::invalid_argument("Central wave step must be positive and finite");
  }

  double maxTimeStep(const State<1>& state,
                     const SpatialOperator<1>& spatial) const override {
    const auto& wave = operatorFor(spatial);
    wave.validate(state);
    return std::min(fixedStep_, wave.waveStepLimit());
  }

  State<1>::Fields advance(const State<1>& state,
                           const SpatialOperator<1>& spatial,
                           double dt) const override {
    const auto& wave = operatorFor(spatial);
    if (!std::isfinite(dt) || dt <= 0.0 ||
        std::abs(dt - fixedStep_) > 1e-10 * fixedStep_ ||
        dt > maxTimeStep(state, spatial) * (1.0 + 1e-12))
      throw std::invalid_argument("Invalid central wave time step");
    auto rates = state.makeFields();
    wave.evaluate(state, rates);
    auto result = state.fields();
    const auto& current = state.component(0);
    const auto& previous = state.component(2);
    for (std::size_t i = 1; i + 1 < current.size(); ++i)
      result[0][i] = 2.0 * current[i] - previous[i] + dt * dt * rates[1][i];
    wave.applyBoundary(result[0], state.time() + dt);
    for (std::size_t i = 0; i < current.size(); ++i) {
      result[1][i] = (result[0][i] - current[i]) / dt;
      result[2][i] = current[i];
    }
    state.validateFields(result);
    return result;
  }

private:
  double fixedStep_;

  static const CentralDifference1D& operatorFor(const SpatialOperator<1>& spatial) {
    const auto* wave = dynamic_cast<const CentralDifference1D*>(&spatial);
    if (!wave)
      throw std::invalid_argument("CentralWaveStepper requires CentralDifference1D");
    return *wave;
  }
};
