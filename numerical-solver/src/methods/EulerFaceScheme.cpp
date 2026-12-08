#include "numerics/methods/schemes/EulerFaceScheme.hpp"
#include "numerics/methods/reconstruction/PrimitiveMinmod.hpp"

#include <string>

namespace {
EulerFaceStates reconstruct(const EulerPrimitiveState& center,
                           const EulerPrimitiveState& delta, std::size_t& replacements) {
  return {reconstruction::edge(center, delta, -0.5, replacements),
          reconstruction::edge(center, delta, 0.5, replacements)};
}
}

EulerFaces EulerFaceScheme::prepare(const std::vector<EulerPrimitiveState>& padded,
    EulerBoundary boundary, const EulerEquations& gas, double dx, double dt) const {
  if (padded.size() < 5 || !(dx > 0) || !(dt >= 0) || !std::isfinite(dt/dx))
    throw std::invalid_argument("Invalid reconstruction grid or step");
  const auto n = padded.size() - 4;
  EulerFaces result;
  result.faces.resize(n + 1);
  for (std::size_t i = 0; i < n; ++i) {
    const auto j = i + 2;
    try {
      const auto pair = edges(padded[j-1], padded[j], padded[j+1], gas, dt/dx,
                              result.replacements);
      result.faces[i].right = pair.left;
      result.faces[i+1].left = pair.right;
    } catch (const std::exception& e) {
      throw std::runtime_error("reconstruction/predictor cell " + std::to_string(i) + ": " + e.what());
    }
  }
  if (boundary == EulerBoundary::Periodic) {
    result.faces.front().left = result.faces.back().left;
    result.faces.back().right = result.faces.front().right;
  } else {
    result.faces.front().left = padded[1];
    result.faces.back().right = padded[n+2];
  }
  return result;
}

EulerFaceStates GodunovKolganScheme::edges(const EulerPrimitiveState& prev,
    const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
    const EulerEquations&, double, std::size_t& replacements) const {
  return reconstruct(cell, reconstruction::slope(prev, cell, next), replacements);
}

EulerFaceStates GodunovKolganRodionovScheme::edges(const EulerPrimitiveState& prev,
    const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
    const EulerEquations& gas, double dtOverDx, std::size_t& replacements) const {
  const auto delta = reconstruction::slope(prev, cell, next);
  const auto pair = reconstruct(cell, delta, replacements);
  const auto left = gas.physicalFlux(pair.left), right = gas.physicalFlux(pair.right);
  auto predicted = gas.toConservative(cell);
  predicted.density -= dtOverDx * (right.mass - left.mass);
  predicted.momentum -= dtOverDx * (right.momentum - left.momentum);
  predicted.energy -= dtOverDx * (right.energy - left.energy);
  const auto w = gas.toPrimitive(predicted);
  const EulerPrimitiveState half{0.5*cell.density + 0.5*w.density,
                                 0.5*cell.velocity + 0.5*w.velocity,
                                 0.5*cell.pressure + 0.5*w.pressure};
  return reconstruct(half, delta, replacements);
}
