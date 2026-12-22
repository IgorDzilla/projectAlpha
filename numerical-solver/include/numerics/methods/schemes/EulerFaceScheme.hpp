#pragma once

#include "../../models/EulerEquations.hpp"
#include "../reconstruction/EulerReconstruction.hpp"
#include "../reconstruction/LimitReconstruction.hpp"
#include <cstddef>
#include <cmath>
#include <stdexcept>
#include <vector>

// Reflective — неподвижная стенка: зеркальная фиктивная ячейка со скоростью -u.
enum class EulerBoundary { Transmissive, Periodic, Reflective };

inline EulerPrimitiveState mirrored(const EulerPrimitiveState& w) {
  return {w.density, -w.velocity, w.pressure};
}

struct EulerFaceStates {
  EulerPrimitiveState left, right;
};

struct EulerFaces {
  std::vector<EulerFaceStates> faces;
  std::size_t replacements = 0;
  // Проходы предельной реконструкции: наибольшее число по переменным.
  std::size_t passes = 0;
  // Время перехода к характеристическим переменным и обратно внутри prepare().
  double characteristicSeconds = 0;
};

/**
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
  /**
   * Число фиктивных ячеек с каждого края, нужное шаблону реконструкции.
   */
  virtual std::size_t ghosts() const { return 1; }
  /**
   * Собирает состояния граней из N ячеек и ghosts() фиктивных с каждого края.
   */
  EulerFaces prepare(const std::vector<EulerPrimitiveState>& padded,
                     EulerBoundary boundary, const EulerEquations& gas,
                     double dx, double dt) const;
protected:
  double slopeScale_;
  EulerReconstruction variables_;
  /** Заполняет result.faces для N+1 граней.
   * По умолчанию края ячеек дают cellEdges(), а внешние стороны крайних граней —
   * фиктивные ячейки, периодический шов или зеркальная стенка.
   */
  virtual void assemble(const std::vector<EulerPrimitiveState>& padded, EulerBoundary boundary,
      const EulerEquations& gas, double dtOverDx, EulerFaces& result) const;
  /** Возвращает состояния на краях всех физических ячеек.
   * По умолчанию каждая ячейка обрабатывается edges() по трём соседям.
   */
  virtual std::vector<EulerFaceStates> cellEdges(const std::vector<EulerPrimitiveState>& padded,
      EulerBoundary boundary, const EulerEquations& gas, double dtOverDx, EulerFaces& result) const;
  /**
   * Возвращает состояния одной ячейки на её левой и правой границах.
   */
  virtual EulerFaceStates edges(const EulerPrimitiveState& prev,
      const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
      const EulerEquations& gas, double dtOverDx, std::size_t& replacements) const;
};

class GodunovScheme final : public EulerFaceScheme {
  /**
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
  /**
   * Ограничивает наклон и восстанавливает состояния на границах ячейки.
   */
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override;
};

class GodunovKolganRodionovScheme final : public EulerFaceScheme {
public:
  using EulerFaceScheme::EulerFaceScheme;
private:
  /**
   * Прогнозирует и восстанавливает состояния на половине шага.
   */
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override;
};

/** Годунов — Колган с предельной реконструкцией (§15б) вместо minmod.
 * Приращения каждой переменной зависят от всей сетки, поэтому схема
 * переопределяет cellEdges(), а не edges().
 */
class SemenovScheme final : public EulerFaceScheme {
public:
  explicit SemenovScheme(double slopeScale = 1.0,
      EulerReconstruction variables = EulerReconstruction::Primitive,
      reconstruction::SlopeStart start = reconstruction::SlopeStart::Minmod,
      reconstruction::SlopeLimit limit = reconstruction::SlopeLimit::Sequential,
      bool predictor = true);
private:
  reconstruction::SlopeStart start_;
  reconstruction::SlopeLimit limit_;
  // Прогноз краёв на половину шага, газовый аналог множителя (1-C)/2 в (15б.3).
  bool predictor_;
  std::vector<EulerFaceStates> cellEdges(const std::vector<EulerPrimitiveState>& padded,
      EulerBoundary boundary, const EulerEquations& gas, double dtOverDx,
      EulerFaces& result) const override;
};
