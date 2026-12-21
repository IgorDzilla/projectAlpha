#pragma once

#include "../../models/Transport.hpp"
#include "../reconstruction/TVDLimiter.hpp"

namespace transport {
// Поток через правую грань ячейки при a > 0, §10.5.
inline double tvdFlux(const TransportEquation1D& model, double left,
                      double cell, double right, double courant,
                      TVDLimiter limiter) {
  const double slope = limitedJump(cell - left, right - cell, limiter);
  return model.physicalFlux(cell + 0.5 * (1 - courant) * slope);
}
}  // namespace transport
