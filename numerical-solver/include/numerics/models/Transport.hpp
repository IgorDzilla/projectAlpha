#pragma once

#include <cmath>
#include <stdexcept>

// u_t + a u_x = 0. Для постоянной a физический поток равен a·u.
class TransportEquation1D {
 public:
  explicit TransportEquation1D(double speed) : speed_(speed) {
    if (!std::isfinite(speed_) || speed_ <= 0.0)
      throw std::invalid_argument(
          "Transport speed must be positive and finite");
  }

  double speed() const noexcept { return speed_; }

  double physicalFlux(double u) const { return speed_ * u; }

  double maxSignalSpeed() const noexcept { return std::abs(speed_); }

 private:
  double speed_;
};
