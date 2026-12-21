#pragma once

#include "numerics/problems/CrossProblem1D.hpp"

enum class CrossEnergy { Internal, Total, Weighted };

struct CrossOptions {
  CrossEnergy energy = CrossEnergy::Internal;
  double cfl = 0.4, nu1 = 0, nu2 = 0;
  double tolerance = 1e-12;
  unsigned maxIterations = 80, maxRetries = 30;
};

struct CrossStep {
  double work = 0, impulse = 0, residual = 0;
  unsigned iterations = 0, retries = 0;
};

class CrossStepper {
public:
  CrossStepper(const CrossProblem1D& problem, CrossOptions options);
  CrossState initialState() const;
  double viscosity(const CrossCell& cell, double jump) const;
  double timeStep(const CrossState& state) const;
  std::vector<double> velocitiesAtTime(const CrossState& state) const;

  // При отказе исходный слой, включая предыдущий шаг, остаётся целым.
  CrossStep advance(CrossState& state, double endTime) const;

private:
  CrossProblem1D problem_;
  CrossOptions options_;
  double force(const CrossState& state, std::size_t j) const;
  void updateViscosity(CrossState& state) const;
  void attempt(const CrossState& old, CrossState& next, CrossStep& info) const;
};
