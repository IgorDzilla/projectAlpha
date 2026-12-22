#pragma once

#include "../../models/EulerEquations.hpp"

#include <optional>

/// Поток массы, импульса и энергии и оценка максимальной скорости сигнала.
struct FaceFluxResult {
  EulerFlux flux;
  double signalSpeed; // Оценка максимального модуля скорости волны на грани.
};

// Одна неподвижная грань. Реконструкция, границы и выбор dt остаются в сеточном операторе.
/// Решатель локальной задачи Римана на неподвижной грани.
class RiemannFlux {
 public:
  virtual ~RiemannFlux() = default;
  /// Вычисляет направленный слева направо поток по двум примитивным состояниям с положительными плотностью и давлением.
  virtual FaceFluxResult operator()(const EulerPrimitiveState& left,
                                    const EulerPrimitiveState& right) const = 0;

  double gamma() const noexcept { return gas_.gamma(); }
  /// Число вызовов решателя с момента его создания.
  virtual std::uint64_t riemannSolves() const noexcept = 0;
  std::uint64_t physicalFluxEvaluations() const noexcept {
    return gas_.physicalFluxEvaluations();
  }
  // Есть значение, если число вызовов одинаково для всех ветвей потока.
  virtual std::optional<std::uint64_t> physicalFluxesPerSolve() const noexcept {
    return std::nullopt;
  }

 protected:
  explicit RiemannFlux(double gamma) : gas_(gamma) {}
  EulerEquations gas_;
};
