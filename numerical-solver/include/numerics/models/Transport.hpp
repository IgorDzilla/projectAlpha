#pragma once

#include <cmath>
#include <stdexcept>

class TransportEquation1D {
 public:
  explicit TransportEquation1D(double speed) : speed_(speed) {
    if (!std::isfinite(speed_) || speed_ <= 0.0)
      throw std::invalid_argument(
          "Transport speed must be positive and finite");
  }

  double speed() const noexcept { return speed_; }

  double physicalFlux(double u) const;

  double maxSignalSpeed() const noexcept;

 private:
  double speed_;
};