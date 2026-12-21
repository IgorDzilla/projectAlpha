#pragma once

#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>

#include "../core/State.hpp"
#include "../models/Transport.hpp"
#include "numerics/core/Mesh.hpp"

class TransportProblem1D {
 public:
  using InitialValue = std::function<double(double)>;

  explicit TransportProblem1D(InitialValue);

  State<1> initialState(const CartesianMesh<1> &mesh, double time = 0.0) const;

  Field<double, 1> exactAverage(const CartesianMesh<1> &mesh,
                                const TransportEquation1D &model,
                                double elapsed) const;

 private:
  InitialValue initial_;
};