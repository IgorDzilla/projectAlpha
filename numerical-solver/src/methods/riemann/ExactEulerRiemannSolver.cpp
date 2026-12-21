    // Адаптировано из riemannSolver/src/exact-riemann-solver.cpp.
#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

// Значение функции одной нелинейной волны f_K(p) и её производной.
struct WaveFunctionValue {
  double value;
  double derivative;
};

struct PressureGuess {
  double value;
  RiemannGuessType type;
};

/*
 * Возвращает локальную акустическую скорость для формул волн.
 */
double soundSpeed(const EulerPrimitiveState& state, double gamma) {
  return std::sqrt(gamma * state.pressure / state.density);
}

/* Вычисляет вклад одной волны f_K(p) и производную для метода Ньютона.
 * При p > p_K использует ударную ветвь, иначе изэнтропическую ветвь веера.
 */
WaveFunctionValue evaluateWaveFunction(double pressure,
                                       const EulerPrimitiveState& state,
                                       double gamma) {
  if (!(pressure > 0.0) || !std::isfinite(pressure)) {
    throw std::domain_error("wave function requires positive pressure");
  }

  if (pressure > state.pressure) {
    const double A = 2.0 / ((gamma + 1.0) * state.density);
    const double B = (gamma - 1.0) / (gamma + 1.0) * state.pressure;
    const double root = std::sqrt(A / (pressure + B));

    return {
        (pressure - state.pressure) * root,
        root * (1.0 -
                (pressure - state.pressure) / (2.0 * (pressure + B))),
    };
  }

  const double a = soundSpeed(state, gamma);
  const double exponent = (gamma - 1.0) / (2.0 * gamma);
  const double ratio = pressure / state.pressure;

  return {
      2.0 * a / (gamma - 1.0) * (std::pow(ratio, exponent) - 1.0),
      std::pow(ratio, -(gamma + 1.0) / (2.0 * gamma)) /
          (state.density * a),
  };
}

/* Выбирает стартовое давление GUESSP для поиска p*.
 * Линейная оценка и приближения двух вееров/скачков ускоряют сходимость.
 */
PressureGuess guessPressure(const EulerPrimitiveState& left,
                            const EulerPrimitiveState& right,
                            double gamma) {
  const double aLeft = soundSpeed(left, gamma);
  const double aRight = soundSpeed(right, gamma);

  // Линеаризованная акустическая оценка (15.18).
  const double zLeft = left.density * aLeft;
  const double zRight = right.density * aRight;
  const double pLinear =
      (left.pressure * zRight + right.pressure * zLeft +
       (left.velocity - right.velocity) * zLeft * zRight) /
      (zLeft + zRight);

  const double pMin = std::min(left.pressure, right.pressure);
  const double pMax = std::max(left.pressure, right.pressure);

  if (pMax / pMin <= 2.0 && pLinear >= pMin && pLinear <= pMax) {
    return {pLinear, RiemannGuessType::Linearized};
  }

  if (pLinear < pMin) {
    // Предположение о двух волнах разрежения (15.19).
    const double z = (gamma - 1.0) / (2.0 * gamma);
    const double numerator =
        aLeft + aRight -
        0.5 * (gamma - 1.0) * (right.velocity - left.velocity);
    const double denominator =
        aLeft / std::pow(left.pressure, z) +
        aRight / std::pow(right.pressure, z);

    return {std::pow(numerator / denominator, 1.0 / z),
            RiemannGuessType::TwoRarefactions};
  }

  // Предположение о двух ударных волнах (15.20).
  // Давление pHat требуется только для приближённой оценки массовых потоков.
  const double pressureFloor =
      std::numeric_limits<double>::epsilon() * pMin;
  const double pHat = std::max(pLinear, pressureFloor);
  const double mLeft = std::sqrt(
      0.5 * left.density *
      ((gamma + 1.0) * pHat + (gamma - 1.0) * left.pressure));
  const double mRight = std::sqrt(
      0.5 * right.density *
      ((gamma + 1.0) * pHat + (gamma - 1.0) * right.pressure));

  const double estimate =
      (mLeft * mRight * (left.velocity - right.velocity) +
       mRight * left.pressure + mLeft * right.pressure) /
      (mLeft + mRight);

  return {std::max(estimate, pressureFloor), RiemannGuessType::TwoShocks};
}

/*
 * Возвращает плотность за волной при общем давлении p*.
 */
double starDensity(const EulerPrimitiveState& state,
                   double pStar,
                   double gamma) {
  if (pStar > state.pressure) {
    // Плотность за ударной волной.
    const double ratio = pStar / state.pressure;
    const double g = (gamma - 1.0) / (gamma + 1.0);
    return state.density * (ratio + g) / (g * ratio + 1.0);
  }

  // Плотность за изэнтропической волной разрежения.
  return state.density *
         std::pow(pStar / state.pressure, 1.0 / gamma);
}

/*
 * Определяет тип и скорости левой волны по p* и u*.
 */
RiemannWaveInfo leftWaveInfo(const EulerPrimitiveState& left,
                      double pStar,
                      double uStar,
                      double gamma) {
  const double aLeft = soundSpeed(left, gamma);

  if (pStar > left.pressure) {
    const double speed =
        left.velocity -
        aLeft *
            std::sqrt((gamma + 1.0) / (2.0 * gamma) *
                          (pStar / left.pressure) +
                      (gamma - 1.0) / (2.0 * gamma));
    return {RiemannWaveType::Shock, speed, speed};
  }

  const double aStar =
      aLeft * std::pow(pStar / left.pressure,
                       (gamma - 1.0) / (2.0 * gamma));
  return {RiemannWaveType::Rarefaction,
          left.velocity - aLeft,  // внешняя граница веера
          uStar - aStar};         // граница веера у контактного разрыва
}

/*
 * Определяет тип и скорости правой волны по p* и u*.
 */
RiemannWaveInfo rightWaveInfo(const EulerPrimitiveState& right,
                       double pStar,
                       double uStar,
                       double gamma) {
  const double aRight = soundSpeed(right, gamma);

  if (pStar > right.pressure) {
    const double speed =
        right.velocity +
        aRight *
            std::sqrt((gamma + 1.0) / (2.0 * gamma) *
                          (pStar / right.pressure) +
                      (gamma - 1.0) / (2.0 * gamma));
    return {RiemannWaveType::Shock, speed, speed};
  }

  const double aStar =
      aRight * std::pow(pStar / right.pressure,
                        (gamma - 1.0) / (2.0 * gamma));
  return {RiemannWaveType::Rarefaction,
          right.velocity + aRight,  // внешняя граница веера
          uStar + aStar};           // граница веера у контактного разрыва
}

/*
 * Вычисляет состояние внутри левого веера по автомодельному лучу S.
 */
EulerPrimitiveState sampleLeftFan(const EulerPrimitiveState& left,
                             double S,
                             double gamma) {
  const double aLeft = soundSpeed(left, gamma);
  const double velocity =
      2.0 / (gamma + 1.0) *
      (aLeft + 0.5 * (gamma - 1.0) * left.velocity + S);
  const double a =
      2.0 / (gamma + 1.0) *
      (aLeft + 0.5 * (gamma - 1.0) * (left.velocity - S));
  const double soundRatio = a / aLeft;

  return {
      left.density * std::pow(soundRatio, 2.0 / (gamma - 1.0)),
      velocity,
      left.pressure *
          std::pow(soundRatio, 2.0 * gamma / (gamma - 1.0)),
  };
}

/*
 * Вычисляет состояние внутри правого веера по автомодельному лучу S.
 */
EulerPrimitiveState sampleRightFan(const EulerPrimitiveState& right,
                              double S,
                              double gamma) {
  const double aRight = soundSpeed(right, gamma);
  const double velocity =
      2.0 / (gamma + 1.0) *
      (-aRight + 0.5 * (gamma - 1.0) * right.velocity + S);
  const double a =
      2.0 / (gamma + 1.0) *
      (aRight - 0.5 * (gamma - 1.0) * (right.velocity - S));
  const double soundRatio = a / aRight;

  return {
      right.density * std::pow(soundRatio, 2.0 / (gamma - 1.0)),
      velocity,
      right.pressure *
          std::pow(soundRatio, 2.0 * gamma / (gamma - 1.0)),
  };
}

}  // namespace

/*
 * Создаёт локальный решатель с проверенными допуском и лимитом итераций.
 */
ExactEulerRiemannSolver::ExactEulerRiemannSolver(double gamma,
                                               ExactRiemannOptions options)
    : gas_(gamma), options_(options) {
  if (!std::isfinite(options_.pressureRtol) || options_.pressureRtol <= 0.0 ||
      options_.maxIterations == 0) {
    throw std::invalid_argument("invalid exact Riemann options");
  }
}

/* Решает один разрыв между двумя постоянными состояниями газа.
 * Находит p*, u*, звёздные состояния, типы и скорости волн; сетка не нужна.
 */
// CHECK: RIEMANN_EXACT
RiemannSolution ExactEulerRiemannSolver::solve(
    const EulerPrimitiveState& left, const EulerPrimitiveState& right) const {
  ++riemannSolves_; // Один вызов solve(), независимо от числа итераций Ньютона.
  gas_.validate(left);
  gas_.validate(right);
  const double gamma = gas_.gamma();
  const double aLeft = soundSpeed(left, gamma);
  const double aRight = soundSpeed(right, gamma);
  const double vacuumLimit = 2.0 * (aLeft + aRight) / (gamma - 1.0);
  if (!std::isfinite(right.velocity - left.velocity) || !std::isfinite(vacuumLimit)) {
    throw std::runtime_error("Riemann velocity scale overflow");
  }
  if (right.velocity - left.velocity >= vacuumLimit) {
    throw std::domain_error("vacuum is not supported by the exact Riemann solver");
  }
  // Ищем общее давление p* между волнами. GUESSP даёт старт для Ньютона;
  // типы волн будут определены уже после нахождения p*.
  const PressureGuess guess = guessPressure(left, right, gamma);
  double pressure = guess.value;
  RiemannSolution result;
  result.left = left;
  result.right = right;
  result.gamma = gamma;
  result.guessType = guess.type;
  result.initialPressure = guess.value;

  // Совпадение скоростей звёздных областей задаёт уравнение для p*:
  // f_L(p*) + f_R(p*) + u_R - u_L = 0.
  bool converged = false;
  for (std::size_t iteration = 1; iteration <= options_.maxIterations; ++iteration) {
    const WaveFunctionValue fLeft = evaluateWaveFunction(pressure, left, gamma);
    const WaveFunctionValue fRight = evaluateWaveFunction(pressure, right, gamma);
    const double residual =
        fLeft.value + fRight.value + right.velocity - left.velocity;
    const double derivative = fLeft.derivative + fRight.derivative;
    if (!(derivative > 0.0) || !std::isfinite(derivative)) {
      throw std::runtime_error("invalid derivative in Newton iteration");
    }

    double nextPressure = pressure - residual / derivative;
    // Как в оригинале: если Ньютон пересёк p=0, делаем половинный шаг.
    if (!(nextPressure > 0.0) || !std::isfinite(nextPressure)) {
      nextPressure = 0.5 * pressure;
    }
    result.relativePressureChange =
        2.0 * std::abs(nextPressure - pressure) / (nextPressure + pressure);
    pressure = nextPressure;
    result.iterations = iteration;
    if (result.relativePressureChange < options_.pressureRtol) {
      converged = true;
      break;
    }
  }
  if (!converged) throw std::runtime_error("Newton method did not converge");

  const double fLeft = evaluateWaveFunction(pressure, left, gamma).value;
  const double fRight = evaluateWaveFunction(pressure, right, gamma).value;
  const double uStar =
      0.5 * (left.velocity + right.velocity + fRight - fLeft);
  result.pStar = pressure;
  result.uStar = uStar;
  // По обе стороны контакта одинаковы p* и u*, но плотности могут различаться.
  result.starLeft = {starDensity(left, pressure, gamma), uStar, pressure};
  result.starRight = {starDensity(right, pressure, gamma), uStar, pressure};
  result.leftWave = leftWaveInfo(left, pressure, uStar, gamma);
  result.rightWave = rightWaveInfo(right, pressure, uStar, gamma);
  result.contactSpeed = uStar;
  gas_.validate(result.starLeft);
  gas_.validate(result.starRight);
  // Включаем и найденные фронты, и исходные акустические скорости.
  for (double speed : {result.leftWave.headSpeed, result.leftWave.tailSpeed,
                       result.rightWave.headSpeed, result.rightWave.tailSpeed,
                       uStar, std::abs(left.velocity) + aLeft,
                       std::abs(right.velocity) + aRight}) {
    if (!std::isfinite(speed)) {
      throw std::runtime_error("non-finite Riemann wave speed");
    }
    result.signalSpeed = std::max(result.signalSpeed, std::abs(speed));
  }
  return result;
}

/* Выбирает состояние найденного решения на автомодельном луче S.
 * Для неподвижной грани S=0; для профиля S=(x-x0)/(t-t0).
 */
EulerPrimitiveState ExactEulerRiemannSolver::sample(const RiemannSolution& solution,
                                          double S) const {
  if (!std::isfinite(S)) {
    throw std::invalid_argument("sample speed S must be finite");
  }
  if (!std::isfinite(solution.gamma) || std::abs(solution.gamma - gas_.gamma()) >
      16.0 * std::numeric_limits<double>::epsilon() * gas_.gamma()) {
    throw std::invalid_argument(
        "solution was produced with a different gamma");
  }

  gas_.validate(solution.left);
  gas_.validate(solution.right);
  gas_.validate(solution.starLeft);
  gas_.validate(solution.starRight);
  for (double speed : {solution.contactSpeed, solution.leftWave.headSpeed,
                       solution.leftWave.tailSpeed, solution.rightWave.headSpeed,
                       solution.rightWave.tailSpeed}) {
    if (!std::isfinite(speed)) {
      throw std::invalid_argument("invalid wave speed in Riemann solution");
    }
  }
  const auto checkedFan = [this](const EulerPrimitiveState& state) {
    gas_.validate(state);
    return state;
  };

  // Контакт движется со скоростью uStar. Сначала выбираем его сторону,
  // затем определяем положение луча относительно нелинейной волны.
  if (S <= solution.contactSpeed) {
    if (solution.leftWave.type == RiemannWaveType::Shock) {
      return S < solution.leftWave.headSpeed ? solution.left
                                             : solution.starLeft;
    }

    if (S <= solution.leftWave.headSpeed) {
      return solution.left;
    }
    if (S >= solution.leftWave.tailSpeed) {
      return solution.starLeft;
    }
    return checkedFan(sampleLeftFan(solution.left, S, gas_.gamma()));
  }

  if (solution.rightWave.type == RiemannWaveType::Shock) {
    return S > solution.rightWave.headSpeed ? solution.right
                                           : solution.starRight;
  }

  if (S >= solution.rightWave.headSpeed) {
    return solution.right;
  }
  if (S <= solution.rightWave.tailSpeed) {
    return solution.starRight;
  }
  return checkedFan(sampleRightFan(solution.right, S, gas_.gamma()));
}

/*
 * Возвращает текстовое имя типа волны для вывода и отчётов.
 */
std::string_view toString(RiemannWaveType type) {
  switch (type) {
    case RiemannWaveType::Shock:
      return "shock";
    case RiemannWaveType::Rarefaction:
      return "rarefaction";
  }
  return "unknown";
}

/*
 * Возвращает текстовое имя начальной оценки давления GUESSP.
 */
std::string_view toString(RiemannGuessType type) {
  switch (type) {
    case RiemannGuessType::Linearized:
      return "linearized";
    case RiemannGuessType::TwoRarefactions:
      return "two-rarefactions";
    case RiemannGuessType::TwoShocks:
      return "two-shocks";
  }
  return "unknown";
}

