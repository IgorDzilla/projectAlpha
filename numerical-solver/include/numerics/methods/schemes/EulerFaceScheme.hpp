#pragma once

#include "../../models/EulerEquations.hpp"
#include <cstddef>
#include <vector>

enum class EulerBoundary { Transmissive, Periodic };

struct EulerFaceStates {
  EulerPrimitiveState left, right;
};

struct EulerFaces {
  std::vector<EulerFaceStates> faces;
  std::size_t replacements = 0;
};

class EulerFaceScheme {
public:
  virtual ~EulerFaceScheme() = default;
  // Буфер содержит N физических ячеек и по две фиктивные с каждого края.
  EulerFaces prepare(const std::vector<EulerPrimitiveState>& padded,
                     EulerBoundary boundary, const EulerEquations& gas,
                     double dx, double dt) const;
protected:
  // Пределы одной ячейки на её левой и правой границах.
  virtual EulerFaceStates edges(const EulerPrimitiveState& prev,
      const EulerPrimitiveState& cell, const EulerPrimitiveState& next,
      const EulerEquations& gas, double dtOverDx, std::size_t& replacements) const = 0;
};

class GodunovScheme final : public EulerFaceScheme {
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState& cell,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override {
    return {cell, cell};
  }
};

class GodunovKolganScheme final : public EulerFaceScheme {
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override;
};

class GodunovKolganRodionovScheme final : public EulerFaceScheme {
  EulerFaceStates edges(const EulerPrimitiveState&, const EulerPrimitiveState&,
      const EulerPrimitiveState&, const EulerEquations&, double, std::size_t&) const override;
};
