#pragma once
#include <cstdint>

// Одномерный идеальный газ. Эти типы общие для модели и локального решателя.
struct EulerPrimitiveState {
  double density = 0.0;  // rho — плотность.
  double velocity = 0.0; // u — скорость вдоль x.
  double pressure = 0.0; // p — давление.
};

struct EulerConservativeState {
  double density = 0.0;  // rho.
  double momentum = 0.0; // rho*u — импульс на единицу объёма.
  double energy = 0.0;   // E — полная энергия на единицу объёма, не на массу.
};

struct EulerFlux {
  double mass = 0.0;     // Поток массы: rho*u.
  double momentum = 0.0; // Поток импульса: rho*u*u + p.
  double energy = 0.0;   // Поток энергии: u*(E+p).
};

// Только физика одного состояния: без сетки, граничных условий и шага по времени.
class EulerEquations {
 public:
  /*
   * Создаёт модель идеального газа с показателем адиабаты gamma > 1.
   */
  explicit EulerEquations(double gamma = 1.4);
  /*
   * Возвращает показатель адиабаты модели.
   */
  double gamma() const noexcept { return gamma_; }

  /*
   * Проверяет физическую допустимость примитивного состояния.
   */
  void validate(const EulerPrimitiveState& state) const;
  /*
   * Переводит (rho,u,p) в сохраняемые (rho,rho*u,E).
   */
  EulerConservativeState toConservative(const EulerPrimitiveState& state) const;
  /*
   * Восстанавливает (rho,u,p) из сохраняемых переменных.
   */
  EulerPrimitiveState toPrimitive(const EulerConservativeState& state) const;
  /*
   * Возвращает скорость звука sqrt(gamma*p/rho).
   */
  double soundSpeed(const EulerPrimitiveState& state) const;
  /*
   * Возвращает физический поток данного состояния.
   */
  EulerFlux physicalFlux(const EulerPrimitiveState& state) const;
  std::uint64_t physicalFluxEvaluations() const noexcept { return physicalFluxEvaluations_; }

 private:
  double gamma_;
  // mutable позволяет вести диагностику внутри const-функции.
  mutable std::uint64_t physicalFluxEvaluations_ = 0;
};
