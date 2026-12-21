#pragma once

#include "TimeIntegrator.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>

/* Трёхстадийный SSP-метод Рунге — Кутты (21.10).
 * Каждая стадия — шаг явного Эйлера с новой реконструкцией по текущей стадии,
 * поэтому монотонность шага Эйлера сохраняется при том же CFL.
 */
// CHECK: RK3_SSP
template <std::size_t Dim> class SspRungeKutta3 final : public TimeIntegrator<Dim> {
public:
  double maxTimeStep(const State<Dim> &state,
                     const SpatialOperator<Dim> &spatial) const override {
    const double limit = spatial.maxExplicitEulerStep(state);
    if (std::isnan(limit) || limit <= 0.0)
      throw std::runtime_error("Invalid SSP RK3 step limit");
    return limit;
  }

  typename State<Dim>::Fields advance(const State<Dim> &state,
                                      const SpatialOperator<Dim> &spatial,
                                      double dt) const override {
    state.validate();
    spatial.validate(state);
    if (!std::isfinite(dt) || dt <= 0.0 || dt > maxTimeStep(state, spatial))
      throw std::invalid_argument("Invalid SSP RK3 time step");
    // u1 = u + dt L(u); u2 = 3/4 u + 1/4 (u1 + dt L(u1)); u = 1/3 u + 2/3 (u2 + dt L(u2)).
    State<Dim> stage = state;
    stage.replaceFields(eulerStep(stage, spatial, dt, 0.0));
    stage.replaceFields(eulerStep(stage, spatial, dt, 0.75, &state));
    return eulerStep(stage, spatial, dt, 1.0 / 3.0, &state);
  }

private:
  /* Возвращает keep·base + (1-keep)·(stage + dt L(stage)).
   * Стадия вычисляется оператором как мгновенная правая часть (dt = 0).
   */
  static typename State<Dim>::Fields eulerStep(const State<Dim> &stage,
      const SpatialOperator<Dim> &spatial, double dt, double keep,
      const State<Dim> *base = nullptr) {
    auto rates = stage.makeFields();
    for (auto &field : rates) field.fill(std::numeric_limits<double>::quiet_NaN());
    spatial.evaluate(stage, rates);
    stage.validateFields(rates);
    auto result = stage.fields();
    for (std::size_t c = 0; c < result.size(); ++c)
      for (std::size_t i = 0; i < result[c].size(); ++i) {
        const double euler = stage.component(c)[i] + dt * rates[c][i];
        result[c][i] = base ? keep * base->component(c)[i] + (1 - keep) * euler : euler;
      }
    stage.validateFields(result);
    return result;
  }
};
