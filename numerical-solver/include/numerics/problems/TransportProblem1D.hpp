#pragma once

#include <functional>
#include <vector>

#include "../core/State.hpp"
#include "../models/Transport.hpp"

// u_t + a u_x = 0, u(x,t₀) = initial(x), периодические границы.
class TransportProblem1D {
 public:
  using InitialValue = std::function<double(double)>;
  explicit TransportProblem1D(InitialValue initial,
                              std::vector<double> breaks = {});

  static TransportProblem1D sine();
  static TransportProblem1D composite();
  State<1> initialState(const CartesianMesh<1>& mesh, double time = 0.0) const;
  Field<double, 1> exactAverage(const CartesianMesh<1>& mesh,
                                const TransportEquation1D& model,
                                double elapsed) const;

 private:
  Field<double, 1> averages(const CartesianMesh<1>& mesh, double shift) const;
  InitialValue initial_;
  std::vector<double> breaks_;
};
