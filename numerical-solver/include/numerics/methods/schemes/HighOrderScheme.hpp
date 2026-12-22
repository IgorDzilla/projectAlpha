#pragma once

#include "EulerFaceScheme.hpp"
#include <array>

enum class HighOrderKind { Eno3, Weno5 };

namespace reconstruction {
// Правая грань центральной ячейки v[2]. Шаблон S_r занимает v[r]…v[r+2].
/// Возвращает значение на правой грани ячейки v[2]. При заданном stencil записывает начало выбранной тройки.
double eno3Edge(const std::array<double, 5>& v, int* stencil = nullptr);
/// Возвращает значение на правой грани v[2] и по запросу три нормированных веса.
double weno5Edge(const std::array<double, 5>& v, std::array<double, 3>* weights = nullptr);
}  // namespace reconstruction

// Для обеих сторон грани нужны шесть соседних ячеек (§21–22).
/// ENO-3 и WENO-5 на трёх фиктивных ячейках с каждой стороны. Параметр positivity включает ограничитель Чжана — Шу.
class HighOrderScheme final : public EulerFaceScheme {
public:
  explicit HighOrderScheme(HighOrderKind kind,
      EulerReconstruction variables = EulerReconstruction::Characteristic,
      bool positivity = true);
  std::size_t ghosts() const override { return 3; }
  // Контактная характеристика слева от грани на последней стадии РК.
  const auto& faceWeights() const { return faceWeights_; }
  // Сколько раз ENO выбрал шаблоны S0, S1, S2 (по компонентам и сторонам граней).
  const std::array<std::size_t, 3>& stencils() const noexcept { return stencils_; }
  // Число ячеек, края которых сжаты к среднему поправкой положительности (22.7).
  std::size_t positivityFixes() const noexcept { return positivityFixes_; }
private:
  HighOrderKind kind_;
  bool positivity_;
  mutable std::array<std::size_t, 3> stencils_{};
  mutable std::vector<std::array<double, 3>> faceWeights_;
  mutable std::size_t positivityFixes_ = 0;
  void assemble(const std::vector<EulerPrimitiveState>& padded, EulerBoundary boundary,
      const EulerEquations& gas, double dtOverDx, EulerFaces& result) const override;
};
