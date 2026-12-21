#include "numerics/diagnostics/DensityMetrics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
// Положительная половина симметричного правила Гаусса–Лежандра на [-1,1].
constexpr std::array<double,8> nodes{
    0.09501250983763744, 0.28160355077925891, 0.45801677765722739, 0.61787624440264375,
    0.75540440835500303, 0.86563120238783174, 0.94457502307323258, 0.98940093499164993};
constexpr std::array<double,8> weights{
    0.18945061045506850, 0.18260341504492359, 0.16915651939500254, 0.14959598881657673,
    0.12462897125553387, 0.09515851168249278, 0.06225352393864789, 0.02715245941175409};

/* Интегрирует точную плотность по непрерывному отрезку внутри одной ячейки.
 * Применяет квадратуру Гаусса после разбиения по положениям фронтов.
 */
double segmentMean(double a, double b, const ExactEulerRiemannSolver& exact,
                   const RiemannSolution& solution, double x0, double elapsed) {
  const double half = (b-a)/2;
  const double mid = a + half;
  double mean = 0;
  for (std::size_t k=0; k<nodes.size(); ++k) {
    for (double node : {-nodes[k], nodes[k]}) {
      // При очень малом elapsed луч может переполниться в постоянной внешней области.
      const double maxRay = std::numeric_limits<double>::max();
      const double ray = std::clamp(std::fma(half, node, mid-x0)/elapsed, -maxRay, maxRay);
      mean += (0.5 * weights[k]) * exact.sample(solution, ray).density;
    }
  }
  return mean;
}
}

/* Строит точные средние плотности по ячейкам для сравнения с FiniteVolume.
 * При elapsed=0 интегрирует ступеньку напрямую; позже использует solve/sample.
 */
Field<double,1> riemannDensityAverages(const CartesianMesh<1>& mesh,
    const ExactEulerRiemannSolver& exact, const EulerPrimitiveState& left,
    const EulerPrimitiveState& right, double x0, double elapsed) {
  // Эталон для сравнения с FiniteVolume: плотность нужна как среднее по
  // каждой ячейке, а не как значение точного решения в её центре.
  if (!std::isfinite(elapsed) || elapsed < 0 || !std::isfinite(x0))
    throw std::invalid_argument("Invalid time or discontinuity for density reference");
  Field<double,1> density(mesh);
  if (elapsed == 0) {
    // Точный интеграл начальной ступеньки, в том числе при разрыве внутри ячейки.
    for (std::size_t i=0; i<density.size(); ++i) {
      const double a = mesh.faceCoordinate(0,i), b = mesh.faceCoordinate(0,i+1);
      const double fraction = std::clamp((x0-a)/(b-a), 0.0, 1.0);
      density[i] = fraction*left.density + (1-fraction)*right.density;
    }
    return density;
  }

  // Решаем исходный разрыв один раз; дальше интегрируем sample() по ячейкам.
  const auto solution = exact.solve(left, right);
  std::array<double,5> waves{solution.leftWave.headSpeed, solution.leftWave.tailSpeed,
      solution.contactSpeed, solution.rightWave.tailSpeed, solution.rightWave.headSpeed};
  for (double& speed : waves) speed = std::fma(speed, elapsed, x0);
  std::sort(waves.begin(), waves.end());
  for (std::size_t i=0; i<density.size(); ++i) {
    const double a = mesh.faceCoordinate(0,i), b = mesh.faceCoordinate(0,i+1);
    double start = a;
    auto addSegment = [&](double end) {
      density[i] += ((end-start)/(b-a)) * segmentMean(start,end,exact,solution,x0,elapsed);
      start = end;
    };
    for (double x : waves)
      if (x > start && x < b) addSegment(x);
    addSegment(b);
  }
  return density;
}

/* Сравнивает численные и точные средние без изменения расчётных полей.
 * Возвращает среднюю абсолютную ошибку и полные вариации обоих профилей.
 */
DensityMetrics compareDensity(const Field<double,1>& numerical, const Field<double,1>& reference) {
  if (!numerical.isCompatibleWith(reference) || numerical.location() != FieldLocation::CellAverage)
    throw std::invalid_argument("Density metrics require cell averages on the same mesh");
  DensityMetrics result{};
  for (std::size_t i=0; i<numerical.size(); ++i) {
    if (!std::isfinite(numerical[i]) || !std::isfinite(reference[i]))
      throw std::invalid_argument("Non-finite density in comparison");
    const double error = std::abs(numerical[i] - reference[i]);
    result.epsilonN += error / numerical.size();
    result.linf = std::max(result.linf, error);
    if (i > 0) {
      result.tvNumerical += std::abs(numerical[i] - numerical[i-1]);
      result.tvExact += std::abs(reference[i] - reference[i-1]);
    }
  }
  return result;
}
