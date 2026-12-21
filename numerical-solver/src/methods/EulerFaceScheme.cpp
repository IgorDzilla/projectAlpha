#include "numerics/methods/schemes/EulerFaceScheme.hpp"
#include "numerics/methods/reconstruction/PrimitiveMinmod.hpp"

#include <string>

namespace {
/* Восстанавливает состояния на краях ячейки из центра и ограниченного наклона.
 * Оба края должны соответствовать одному наклону относительно центра.
 */
EulerFaceStates reconstruct(const EulerPrimitiveState& center,
    const reconstruction::Increment& delta, const EulerEquations& gas,
    EulerReconstruction variables, std::size_t& replacements) {
  std::size_t rejected = 0;
  const auto left = reconstruction::reconstructedEdge(center, delta, -0.5, gas, variables, rejected);
  const auto right = reconstruction::reconstructedEdge(center, delta, 0.5, gas, variables, rejected);
  // При односторонней замене полусумма краёв уже не равна центру.
  // Обнуляем наклон всей ячейки, учитывая только недопустимые кандидаты.
  replacements += rejected;
  if (rejected) return {center, center};
  return {left, right};
}
}

/* Собирает левое и правое состояния каждой грани по выбранной схеме.
 * padded содержит по одной фиктивной ячейке с каждой стороны физических ячеек.
 */
EulerFaces EulerFaceScheme::prepare(const std::vector<EulerPrimitiveState>& padded,
    EulerBoundary boundary, const EulerEquations& gas, double dx, double dt) const {
  // На каждой физической ячейке виртуальный edges() выбирает формулу схемы.
  if (padded.size() < 3 || !(dx > 0) || !(dt >= 0) || !std::isfinite(dt/dx))
    throw std::invalid_argument("Invalid reconstruction grid or step");
  const auto n = padded.size() - 2;
  EulerFaces result;
  result.faces.resize(n + 1);
  for (std::size_t i = 0; i < n; ++i) {
    // Первая физическая ячейка стоит после левой фиктивной.
    const auto j = i + 1;
    try {
      const auto pair = edges(padded[j-1], padded[j], padded[j+1], gas, dt/dx,
                              result.replacements);
      // Правая сторона грани i принадлежит ячейке i; левая сторона следующей
      // грани принадлежит той же ячейке. Позже FiniteVolume решит разрыв на грани.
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
    result.faces.front().left = padded[0];
    result.faces.back().right = padded[n+1];
  }
  return result;
}

/*
 * Восстанавливает примитивные значения у граней с ограничителем minmod.
 */
// CHECK: KOLGAN_RECON
EulerFaceStates GodunovKolganScheme::edges(const EulerPrimitiveState& prev,
    const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
    const EulerEquations& gas, double, std::size_t& replacements) const {
  // minmod обнуляет наклон при смене знака приращений.
  const auto delta = reconstruction::limitedIncrement(prev, cell, next, gas, variables_, slopeScale_);
  return reconstruct(cell, delta, gas, variables_, replacements);
}

/*
 * Прогнозирует состояние на половине шага и восстанавливает его у граней.
 */
// CHECK: GKR_PREDICTOR
EulerFaceStates GodunovKolganRodionovScheme::edges(const EulerPrimitiveState& prev,
    const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
    const EulerEquations& gas, double dtOverDx, std::size_t& replacements) const {
  // Сначала реконструкция, затем локальный прогноз по потокам на фактический dt.
  // Усреднение cell и predicted даёт состояние на половине шага для граней.
  const auto delta = reconstruction::limitedIncrement(prev, cell, next, gas, variables_, slopeScale_);
  const auto pair = reconstruct(cell, delta, gas, variables_, replacements);
  const auto left = gas.physicalFlux(pair.left), right = gas.physicalFlux(pair.right);
  auto predicted = gas.toConservative(cell);
  predicted.density -= dtOverDx * (right.mass - left.mass);
  predicted.momentum -= dtOverDx * (right.momentum - left.momentum);
  predicted.energy -= dtOverDx * (right.energy - left.energy);
  const auto w = gas.toPrimitive(predicted);
  const EulerPrimitiveState half{0.5*cell.density + 0.5*w.density,
                                 0.5*cell.velocity + 0.5*w.velocity,
                                 0.5*cell.pressure + 0.5*w.pressure};
  return reconstruct(half, delta, gas, variables_, replacements);
}
