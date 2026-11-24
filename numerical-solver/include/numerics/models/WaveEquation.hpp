#pragma once

#include <cmath>
#include <stdexcept>

class WaveEquation1D {
public:
  explicit WaveEquation1D(double speed) : speed_(speed) {
    if (!std::isfinite(speed_) || speed_ <= 0.0)
      throw std::invalid_argument("Wave speed must be positive and finite");
  }

  double speed() const noexcept { return speed_; }
  double acceleration(double secondDifference, double dx) const {
    return (speed_ / dx) * (speed_ / dx) * secondDifference;
  }

private:
  double speed_;
};
