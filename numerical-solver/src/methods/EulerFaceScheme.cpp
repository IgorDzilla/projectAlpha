#include "numerics/methods/schemes/EulerFaceScheme.hpp"
#include "numerics/methods/reconstruction/PrimitiveMinmod.hpp"

#include <algorithm>
#include <array>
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

/* Прогноз на половину шага по потокам краевых состояний (предиктор ГКР).
 * Края восстанавливаются от прогноза с тем же приращением.
 */
EulerFaceStates halfStep(const EulerPrimitiveState& cell, const reconstruction::Increment& delta,
    const EulerEquations& gas, EulerReconstruction variables, double dtOverDx,
    std::size_t& replacements) {
  const auto pair = reconstruct(cell, delta, gas, variables, replacements);
  const auto left = gas.physicalFlux(pair.left), right = gas.physicalFlux(pair.right);
  auto predicted = gas.toConservative(cell);
  predicted.density -= dtOverDx * (right.mass - left.mass);
  predicted.momentum -= dtOverDx * (right.momentum - left.momentum);
  predicted.energy -= dtOverDx * (right.energy - left.energy);
  const auto w = gas.toPrimitive(predicted);
  const EulerPrimitiveState half{0.5*cell.density + 0.5*w.density,
                                 0.5*cell.velocity + 0.5*w.velocity,
                                 0.5*cell.pressure + 0.5*w.pressure};
  return reconstruct(half, delta, gas, variables, replacements);
}
}

/* Собирает левое и правое состояния каждой грани по выбранной схеме.
 * padded содержит по одной фиктивной ячейке с каждой стороны физических ячеек.
 */
EulerFaces EulerFaceScheme::prepare(const std::vector<EulerPrimitiveState>& padded,
    EulerBoundary boundary, const EulerEquations& gas, double dx, double dt) const {
  // На каждой физической ячейке виртуальный edges() выбирает формулу схемы.
  const auto g = ghosts();
  if (padded.size() < 2 * g + 1 || !(dx > 0) || !(dt >= 0) || !std::isfinite(dt/dx))
    throw std::invalid_argument("Invalid reconstruction grid or step");
  EulerFaces result;
  result.faces.resize(padded.size() - 2 * g + 1);
  assemble(padded, boundary, gas, dt/dx, result);
  return result;
}

void EulerFaceScheme::assemble(const std::vector<EulerPrimitiveState>& padded,
    EulerBoundary boundary, const EulerEquations& gas, double dtOverDx, EulerFaces& result) const {
  const auto n = padded.size() - 2;
  const auto cells = cellEdges(padded, boundary, gas, dtOverDx, result);
  if (cells.size() != n) throw std::logic_error("Scheme returned wrong number of cells");
  for (std::size_t i = 0; i < n; ++i) {
    // Правая сторона грани i принадлежит ячейке i; левая сторона следующей
    // грани принадлежит той же ячейке. Позже FiniteVolume решит разрыв на грани.
    result.faces[i].right = cells[i].left;
    result.faces[i+1].left = cells[i].right;
  }
  if (boundary == EulerBoundary::Periodic) {
    result.faces.front().left = result.faces.back().left;
    result.faces.back().right = result.faces.front().right;
  } else if (boundary == EulerBoundary::Reflective) {
    // Зеркало восстановленного края даёт на стенке нулевой поток массы.
    result.faces.front().left = mirrored(result.faces.front().right);
    result.faces.back().right = mirrored(result.faces.back().left);
  } else {
    result.faces.front().left = padded[0];
    result.faces.back().right = padded[n+1];
  }
}

std::vector<EulerFaceStates> EulerFaceScheme::cellEdges(
    const std::vector<EulerPrimitiveState>& padded, EulerBoundary,
    const EulerEquations& gas, double dtOverDx, EulerFaces& result) const {
  const auto n = padded.size() - 2;
  std::vector<EulerFaceStates> cells(n);
  for (std::size_t i = 0; i < n; ++i) {
    // Первая физическая ячейка стоит после левой фиктивной.
    const auto j = i + 1;
    try {
      cells[i] = edges(padded[j-1], padded[j], padded[j+1], gas, dtOverDx, result.replacements);
    } catch (const std::exception& e) {
      throw std::runtime_error("reconstruction/predictor cell " + std::to_string(i) + ": " + e.what());
    }
  }
  return cells;
}

EulerFaceStates EulerFaceScheme::edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
    const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const {
  throw std::logic_error("Scheme does not reconstruct cells one by one");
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
  return halfStep(cell, delta, gas, variables_, dtOverDx, replacements);
}

SemenovScheme::SemenovScheme(double slopeScale, EulerReconstruction variables,
    reconstruction::SlopeStart start, reconstruction::SlopeLimit limit, bool predictor)
    : EulerFaceScheme(slopeScale, variables), start_(start), limit_(limit), predictor_(predictor) {
  // Предел определяется для скалярных средних; характеристические амплитуды
  // в этой схеме зависят от ячейки и не образуют одной сеточной функции.
  if (variables == EulerReconstruction::Characteristic)
    throw std::invalid_argument("Semenov scheme supports primitive or conservative variables");
  reconstruction::slopeStartName(start);
  reconstruction::slopeLimitName(limit);
}

/*
 * Строит предельные приращения каждой переменной по всей сетке и восстанавливает края ячеек.
 */
std::vector<EulerFaceStates> SemenovScheme::cellEdges(
    const std::vector<EulerPrimitiveState>& padded, EulerBoundary boundary,
    const EulerEquations& gas, double dtOverDx, EulerFaces& result) const {
  const auto n = padded.size() - 2;
  // Периодический предел считается по физическим ячейкам, чтобы шов делил запас грани,
  // как внутренние грани. При свободном выходе фиктивные копии дают s = 0 у края.
  const bool periodic = boundary == EulerBoundary::Periodic;
  const std::size_t first = periodic ? 1 : 0, count = periodic ? n : n + 2;
  std::array<std::vector<double>, 3> values;
  for (auto& v : values) v.resize(count);
  for (std::size_t k = 0; k < count; ++k) {
    const auto& w = padded[first + k];
    if (variables_ == EulerReconstruction::Conservative) {
      const auto q = gas.toConservative(w);
      values[0][k] = q.density, values[1][k] = q.momentum, values[2][k] = q.energy;
    } else {
      values[0][k] = w.density, values[1][k] = w.velocity, values[2][k] = w.pressure;
    }
  }
  std::array<reconstruction::Slopes, 3> slopes;
  for (std::size_t c = 0; c < 3; ++c) {
    slopes[c] = reconstruction::cellSlopes(values[c], start_, limit_, periodic);
    result.passes = std::max(result.passes, slopes[c].passes);
  }
  std::vector<EulerFaceStates> cells(n);
  for (std::size_t i = 0; i < n; ++i) {
    const auto k = periodic ? i : i + 1;
    const reconstruction::Increment delta{slopeScale_ * slopes[0].values[k],
        slopeScale_ * slopes[1].values[k], slopeScale_ * slopes[2].values[k]};
    try {
      cells[i] = predictor_
          ? halfStep(padded[i+1], delta, gas, variables_, dtOverDx, result.replacements)
          : reconstruct(padded[i+1], delta, gas, variables_, result.replacements);
    } catch (const std::exception& e) {
      throw std::runtime_error("reconstruction cell " + std::to_string(i) + ": " + e.what());
    }
  }
  return cells;
}
