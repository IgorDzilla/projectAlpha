#pragma once

#include "numerics/models/EulerEquations.hpp"

// Приближённый поток на неподвижной грани между состояниями left и right.
class RoeRiemannSolver {
 public:
  // Режим без поправки нужен для сравнения на трансзвуковом разрежении.
  explicit RoeRiemannSolver(double gamma = 1.4, bool entropyFix = true);

  EulerFlux flux(const EulerPrimitiveState& left,
                 const EulerPrimitiveState& right) const;

 private:
  EulerEquations gas_;
  bool entropyFix_;
};
