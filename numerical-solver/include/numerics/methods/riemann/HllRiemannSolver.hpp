#pragma once

#include "numerics/models/EulerEquations.hpp"

enum class HllSpeedEstimate { Davis, Einfeldt, Toro };

struct HllWaveSpeeds {
  double left;
  double right;
};

class HllRiemannSolver {
 public:
  explicit HllRiemannSolver(double gamma = 1.4,
                            HllSpeedEstimate estimate = HllSpeedEstimate::Einfeldt);

  // Оценки скоростей двух крайних волн. Их также можно использовать в HLLC.
  HllWaveSpeeds waveSpeeds(const EulerPrimitiveState& left,
                           const EulerPrimitiveState& right) const;

  EulerFlux flux(const EulerPrimitiveState& left,
                 const EulerPrimitiveState& right) const;

 private:
  EulerEquations gas_;
  HllSpeedEstimate estimate_;
};
