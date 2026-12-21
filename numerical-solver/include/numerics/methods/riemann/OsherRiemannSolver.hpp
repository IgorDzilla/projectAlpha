#pragma once

#include "numerics/models/EulerEquations.hpp"

enum class OsherOrdering { P, O };

// Поток Ошера — Соломона через неподвижную грань.
class OsherRiemannSolver {
 public:
  // P: семейства 1 -> 2 -> 3. O: семейства 3 -> 2 -> 1.
  explicit OsherRiemannSolver(double gamma = 1.4,
                              OsherOrdering ordering = OsherOrdering::P);

  EulerFlux flux(const EulerPrimitiveState& left,
                 const EulerPrimitiveState& right) const;

 private:
  EulerEquations gas_;
  OsherOrdering ordering_;
};
