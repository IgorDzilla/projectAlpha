#pragma once

#include "../../models/EulerEquations.hpp"

#include <optional>

struct FaceFluxResult {
  EulerFlux flux;
  double signalSpeed; // Оценка максимального модуля скорости волны на грани.
};

// Одна неподвижная грань. Реконструкция, границы и выбор dt остаются в сеточном операторе.
class RiemannFlux {
 public:
  virtual ~RiemannFlux() = default;
  virtual FaceFluxResult operator()(const EulerPrimitiveState& left,
                                    const EulerPrimitiveState& right) const = 0;

  double gamma() const noexcept { return gas_.gamma(); }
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
