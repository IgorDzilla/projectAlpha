#pragma once

#include "../core/State.hpp"

struct CavityOptions {
  std::size_t nx = 33, ny = 33;  // узлы, включая стенки
  double reynolds = 100, mach = 0.05, lidVelocity = 1, initialDensity = 1;
  double cfl = 0.4;
  bool alternate = true;
};

struct CavityMetrics {
  double mass = 0, kinetic = 0, speed = 0, minDensity = 0, maxDensity = 0;
};

// Квадрат единичной длины. Сетка принадлежит решателю, состояния ссылаются на неё.
class CavityStepper {
 public:
  explicit CavityStepper(CavityOptions options);
  CavityStepper(const CavityStepper&) = delete;
  CavityStepper& operator=(const CavityStepper&) = delete;
  const State<2>& state() const { return current_; }
  const CartesianMesh<2>& mesh() const { return mesh_; }
  std::size_t steps() const { return steps_; }
  double soundSpeed() const { return c_; }
  double viscosity() const { return mu_; }
  double timeStep() const;
  double advance(double endTime);
  CavityMetrics metrics() const;

 private:
  CavityOptions opt_;
  CartesianMesh<2> mesh_;
  State<2> current_, star_, next_;
  std::vector<double> u_, v_, xx_, xy_, yy_;
  double c_, mu_;
  std::size_t steps_ = 0;

  void stage(const State<2>& in, State<2>& out, double dt, bool forward, bool correct);
  void walls(const State<2>& in, State<2>& out, double dt, bool correct);
  void validate(const State<2>& s, const char* stage) const;
};
