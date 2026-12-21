#pragma once

#include "../../models/EulerEquations.hpp"
#include "../reconstruction/EulerReconstruction.hpp"
#include <cstddef>
#include <cmath>
#include <stdexcept>
#include <vector>

enum class EulerBoundary { Transmissive, Periodic };

struct EulerFaceStates {
  EulerPrimitiveState left, right;
};

struct EulerFaces {
  std::vector<EulerFaceStates> faces;
  std::size_t replacements = 0;
};

/*
 * Готовит левое и правое состояния для всех граней сетки.
 */
class EulerFaceScheme {
public:
  explicit EulerFaceScheme(double slopeScale = 1.0,
      EulerReconstruction variables = EulerReconstruction::Primitive)
      : slopeScale_(slopeScale), variables_(variables) {
    if (!std::isfinite(slopeScale) || slopeScale < 0 || slopeScale > 1)
      throw std::invalid_argument("Slope scale must lie in [0,1]");
    reconstructionName(variables);
  }
  virtual ~EulerFaceScheme() = default;
  /*
   * Собирает состояния граней из N ячеек и одной фиктивной с каждого края.
   */
  EulerFaces prepare(const std::vector<EulerPrimitiveState>& padded,
                     EulerBoundary boundary, const EulerEquations& gas,
                     double dx, double dt) const;
protected:
  double slopeScale_;
  EulerReconstruction variables_;
  /*
   * Возвращает состояния одной ячейки на её левой и правой границах.
   */
  virtual EulerFaceStates edges(const EulerPrimitiveState& prev,
      const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
      const EulerEquations& gas, double dtOverDx, std::size_t& replacements) const = 0;
};

class GodunovScheme final : public EulerFaceScheme {
  /*
   * Передаёт постоянное состояние ячейки на обе её границы.
   */
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState& cell,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override {
    return {cell, cell};
  }
};

class GodunovKolganScheme final : public EulerFaceScheme {
public:
  using EulerFaceScheme::EulerFaceScheme;
private:
  /*
   * Ограничивает наклон и восстанавливает состояния на границах ячейки.
   */
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override;
};

class GodunovKolganRodionovScheme final : public EulerFaceScheme {
public:
  using EulerFaceScheme::EulerFaceScheme;
private:
  /*
   * Прогнозирует и восстанавливает состояния на половине шага.
   */
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override;
};
