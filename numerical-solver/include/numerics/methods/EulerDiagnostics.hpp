#pragma once

#include <cstddef>
#include <cstdint>

/* Счётчики сеточного оператора газовой динамики для run.txt.
 * Операторам без реконструкции или задачи Римана подходят нулевые значения.
 */
class EulerDiagnostics {
 public:
  virtual ~EulerDiagnostics() = default;
  virtual std::size_t replacements() const noexcept { return 0; }
  virtual std::uint64_t riemannSolves() const noexcept { return 0; }
  virtual std::uint64_t physicalFluxEvaluations() const noexcept = 0;
  virtual std::size_t reconstructions() const noexcept { return 0; }
  virtual std::size_t totalPasses() const noexcept { return 0; }
  virtual std::size_t maxPasses() const noexcept { return 0; }
  virtual double reconstructionSeconds() const noexcept { return 0; }
  virtual double characteristicSeconds() const noexcept { return 0; }
  virtual double riemannSeconds() const noexcept { return 0; }
  virtual std::size_t ghostCells() const = 0;
};
