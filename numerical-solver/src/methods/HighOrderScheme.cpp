#include "numerics/methods/schemes/HighOrderScheme.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>

namespace {
// Vec — тройка величин одной ячейки или грани: (rho, rho u, E), (rho, u, p) или амплитуды волн.
using Vec = std::array<double, 3>;
using Mat = std::array<Vec, 3>;
// Window — пять соседних средних одной скалярной величины, центр — v[2].
using Window = std::array<double, 5>;

Vec conservative(const EulerPrimitiveState& w, double gamma) {
  return {w.density, w.density * w.velocity,
          w.pressure / (gamma - 1) + 0.5 * w.density * w.velocity * w.velocity};
}

double pressure(const Vec& q, double gamma) {
  return (gamma - 1) * (q[2] - 0.5 * q[1] * q[1] / q[0]);
}

Vec multiply(const Mat& m, const Vec& v) {
  return {m[0][0]*v[0] + m[0][1]*v[1] + m[0][2]*v[2],
          m[1][0]*v[0] + m[1][1]*v[1] + m[1][2]*v[2],
          m[2][0]*v[0] + m[2][1]*v[1] + m[2][2]*v[2]};
}

struct Eigen {
  Mat left, right;
};

// Общий базис для шести ячеек у грани (§21.12). Скорость и энтальпия
// усредняются арифметически. Столбцы right соответствуют u−c, u, u+c.
// CHECK: CHAR_VARS
Eigen eigen(const EulerPrimitiveState& a, const EulerPrimitiveState& b, double gamma) {
  const auto enthalpy = [gamma](const EulerPrimitiveState& w) {
    return gamma / (gamma - 1) * w.pressure / w.density + 0.5 * w.velocity * w.velocity;
  };
  const double u = 0.5 * (a.velocity + b.velocity);
  const double h = 0.5 * (enthalpy(a) + enthalpy(b));
  const double c2 = (gamma - 1) * (h - 0.5 * u * u);
  if (!(c2 > 0) || !std::isfinite(c2))
    throw std::runtime_error("Invalid sound speed in characteristic reconstruction");
  const double c = std::sqrt(c2);
  const double b1 = (gamma - 1) / c2, b2 = 0.5 * b1 * u * u;
  Eigen e;
  e.right = {{{1, 1, 1}, {u - c, u, u + c}, {h - u * c, 0.5 * u * u, h + u * c}}};
  e.left = {{{0.5 * (b2 + u / c), -0.5 * (b1 * u + 1 / c), 0.5 * b1},
             {1 - b2, b1 * u, -b1},
             {0.5 * (b2 - u / c), -0.5 * (b1 * u - 1 / c), 0.5 * b1}}};
  return e;
}

/* Значение ENO-3 на правой (right = true) или левой грани ячейки v[2].
 * Шаблон выбирается по модулям разделённых разностей (21.3); при равенстве — правый.
 */
// CHECK: ENO3_RECON
double enoValue(const Window& v, bool right, int* stencil) {
  // Вторая разделённая разность (без множителя 1/2h²) в точке k.
  const auto d2 = [&](int k) { return v[k+1] - 2 * v[k] + v[k-1]; };
  // Шаг 1: к ячейке v[2] добавляем соседа с меньшей первой разностью.
  // Шаг 2: к паре добавляем третью ячейку с меньшей второй разностью.
  // r — номер левой ячейки итогового шаблона: 0 → {v0,v1,v2}, 1 → {v1,v2,v3}, 2 → {v2,v3,v4}.
  int r;
  if (std::abs(v[2] - v[1]) < std::abs(v[3] - v[2]))
    r = std::abs(d2(1)) < std::abs(d2(2)) ? 0 : 1;
  else
    r = std::abs(d2(2)) < std::abs(d2(3)) ? 1 : 2;
  if (stencil) *stencil = r;
  // Коэффициенты параболы по трём средним шаблона S_r для правой и левой граней.
  static constexpr double toRight[3][3] = {{1./3, -7./6, 11./6}, {-1./6, 5./6, 1./3}, {1./3, 5./6, -1./6}};
  static constexpr double toLeft[3][3] = {{-1./6, 5./6, 1./3}, {1./3, 5./6, -1./6}, {11./6, -7./6, 1./3}};
  // Строка r таблицы — веса трёх средних шаблона S_r = {v[r], v[r+1], v[r+2]}.
  const auto& k = right ? toRight[r] : toLeft[r];
  return k[0] * v[r] + k[1] * v[r+1] + k[2] * v[r+2];
}

// Левая грань ячейки — это правая грань в зеркальных данных (для WENO).
Window reversed(const Window& v) { return {v[4], v[3], v[2], v[1], v[0]}; }

/* Наибольшее theta в [0,1], при котором Ū + theta(U - Ū) имеет rho и p не ниже floor·Ū (22.7).
 * Множество допустимых theta — отрезок [0, theta*]: rho линейна, p вогнута по U.
 */
double positiveFraction(const Vec& mean, const Vec& edge, double gamma, double floor) {
  const double minDensity = floor * mean[0], minPressure = floor * pressure(mean, gamma);
  const auto along = [&](double theta) {
    return Vec{mean[0] + theta * (edge[0] - mean[0]), mean[1] + theta * (edge[1] - mean[1]),
               mean[2] + theta * (edge[2] - mean[2])};
  };
  double theta = 1;
  if (!(edge[0] >= minDensity)) theta = (mean[0] - minDensity) / (mean[0] - edge[0]);
  const auto q = along(theta);
  if (q[0] >= minDensity && pressure(q, gamma) >= minPressure) return theta;
  double lo = 0, hi = theta;
  for (int iteration = 0; iteration < 60; ++iteration) {
    const double mid = 0.5 * (lo + hi);
    const auto m = along(mid);
    (m[0] >= minDensity && pressure(m, gamma) >= minPressure ? lo : hi) = mid;
  }
  return lo;
}
}  // namespace

namespace reconstruction {
double eno3Edge(const Window& v, int* stencil) { return enoValue(v, true, stencil); }

/* WENO-5 Цзяна — Шу: выпуклая комбинация трёх парабол ENO с весами (22.3)-(22.6).
 */
// CHECK: WENO5_WEIGHTS
double weno5Edge(const Window& v, std::array<double, 3>* weights) {
  // q_r — значение параболы шаблона S_r на правой грани (те же коэффициенты, что в ENO).
  const double q0 = (2 * v[0] - 7 * v[1] + 11 * v[2]) / 6;
  const double q1 = (-v[1] + 5 * v[2] + 2 * v[3]) / 6;
  const double q2 = (2 * v[2] + 5 * v[3] - v[4]) / 6;
  const auto square = [](double x) { return x * x; };
  // beta_r — индикатор гладкости: интеграл квадратов производных параболы S_r (22.4).
  // На гладком решении все beta ~ h², у разрыва beta ~ 1.
  const double b0 = 13. / 12 * square(v[0] - 2 * v[1] + v[2]) + 0.25 * square(v[0] - 4 * v[1] + 3 * v[2]);
  const double b1 = 13. / 12 * square(v[1] - 2 * v[2] + v[3]) + 0.25 * square(v[1] - v[3]);
  const double b2 = 13. / 12 * square(v[2] - 2 * v[3] + v[4]) + 0.25 * square(3 * v[2] - 4 * v[3] + v[4]);
  // Ненормированные веса alpha_r = d_r / (eps + beta_r)² (22.5), d = (0.1, 0.6, 0.3):
  // на гладком решении веса → d и комбинация даёт пятый порядок,
  // шаблон с разрывом получает вес ~h⁴ и почти не участвует (поведение ENO).
  constexpr double eps = 1e-6;
  const double a0 = 0.1 / square(eps + b0), a1 = 0.6 / square(eps + b1), a2 = 0.3 / square(eps + b2);
  if (weights) {
    const double sum = a0 + a1 + a2;
    *weights = {a0 / sum, a1 / sum, a2 / sum};
  }
  return (a0 * q0 + a1 * q1 + a2 * q2) / (a0 + a1 + a2);
}
}  // namespace reconstruction

HighOrderScheme::HighOrderScheme(HighOrderKind kind, EulerReconstruction variables, bool positivity)
    : EulerFaceScheme(1.0, variables), kind_(kind), positivity_(positivity) {
  if (kind != HighOrderKind::Eno3 && kind != HighOrderKind::Weno5)
    throw std::invalid_argument("Unknown high-order scheme");
}

/* Грань f лежит между ячейками c = f+2 и c+1 массива padded (три фиктивные слева).
 * Левое состояние — правый край ячейки c по c-2..c+2, правое — левый край c+1 по c-1..c+3.
 */
void HighOrderScheme::assemble(const std::vector<EulerPrimitiveState>& padded,
    EulerBoundary boundary, const EulerEquations& gas, double, EulerFaces& result) const {
  using Clock = std::chrono::steady_clock;
  const double gamma = gas.gamma();
  const auto faces = result.faces.size();
  // Восстановление одной скалярной компоненты на правом (right) или левом крае v[2].
  const auto value = [&](const Window& v, bool right, Vec* weights = nullptr) {
    if (kind_ == HighOrderKind::Weno5) return reconstruction::weno5Edge(right ? v : reversed(v), weights);
    int stencil = 0;
    const double x = enoValue(v, right, &stencil);
    ++stencils_[stencil];
    if (weights) { *weights = {}; (*weights)[stencil] = 1; }
    return x;
  };
  // Края в консервативных переменных: левая и правая стороны каждой грани.
  std::vector<Vec> leftQ(faces), rightQ(faces);
  if (variables_ == EulerReconstruction::Characteristic) {
    // Шаг 1: амплитуды w[f][k] = L_f U_{c-2+k}, k = 0..5, в базисе грани f.
    auto start = Clock::now();
    std::vector<Eigen> basis(faces);
    std::vector<std::array<Vec, 6>> w(faces);
    for (std::size_t f = 0; f < faces; ++f) {
      const auto c = f + 2;
      try { basis[f] = eigen(padded[c], padded[c+1], gamma); }
      catch (const std::exception& e) {
        throw std::runtime_error("face " + std::to_string(f) + ": " + e.what());
      }
      for (std::size_t k = 0; k < 6; ++k)
        w[f][k] = multiply(basis[f].left, conservative(padded[c-2+k], gamma));
    }
    double seconds = std::chrono::duration<double>(Clock::now() - start).count();
    // Шаг 2: каждая амплитуда восстанавливается как скаляр.
    // wl — правый край ячейки c (по w[0..4]), wr — левый край ячейки c+1 (по w[1..5]).
    faceWeights_.resize(faces);
    std::vector<Vec> wl(faces), wr(faces);
    for (std::size_t f = 0; f < faces; ++f)
      for (std::size_t m = 0; m < 3; ++m) {
        wl[f][m] = value({w[f][0][m], w[f][1][m], w[f][2][m], w[f][3][m], w[f][4][m]}, true,
                         m == 1 ? &faceWeights_[f] : nullptr);
        wr[f][m] = value({w[f][1][m], w[f][2][m], w[f][3][m], w[f][4][m], w[f][5][m]}, false);
      }
    // Шаг 3: обратно к консервативным переменным тем же базисом R_f.
    start = Clock::now();
    for (std::size_t f = 0; f < faces; ++f) {
      leftQ[f] = multiply(basis[f].right, wl[f]);
      rightQ[f] = multiply(basis[f].right, wr[f]);
    }
    seconds += std::chrono::duration<double>(Clock::now() - start).count();
    result.characteristicSeconds += seconds;
  } else {
    // Без характеристик: покомпонентно в (rho, u, p) или (rho, rho u, E), для сравнения в ДЗ.
    const bool primitive = variables_ == EulerReconstruction::Primitive;
    std::vector<Vec> cells(padded.size());
    for (std::size_t k = 0; k < padded.size(); ++k)
      cells[k] = primitive ? Vec{padded[k].density, padded[k].velocity, padded[k].pressure}
                           : conservative(padded[k], gamma);
    const auto toQ = [&](const Vec& x) {
      return primitive ? conservative({x[0], x[1], x[2]}, gamma) : x;
    };
    for (std::size_t f = 0; f < faces; ++f) {
      const auto c = f + 2;
      Vec l, r;
      for (std::size_t m = 0; m < 3; ++m) {
        l[m] = value({cells[c-2][m], cells[c-1][m], cells[c][m], cells[c+1][m], cells[c+2][m]}, true);
        r[m] = value({cells[c-1][m], cells[c][m], cells[c+1][m], cells[c+2][m], cells[c+3][m]}, false);
      }
      leftQ[f] = toQ(l);
      rightQ[f] = toQ(r);
    }
  }
  // CHECK: POSITIVITY
  if (positivity_) {
    // Ячейка c владеет правым краем leftQ[c-2] и левым краем rightQ[c-3].
    // Оба края сжимаются к среднему с одним theta, поэтому среднее сохраняется.
    // Кроме краёв проверяется внутреннее значение U* из разложения
    // Ū = w U⁻ + w U⁺ + (1-2w) U* (Чжан — Шу): без него среднее на следующем шаге
    // может стать отрицательным даже при положительных краях (Торо-2).
    const double w = kind_ == HighOrderKind::Weno5 ? 1. / 12 : 1. / 6;
    // Край с почти нулевой плотностью даёт огромную скорость звука и неустойчивость
    // при выбранном по средним шаге, поэтому rho и p краёв не ниже 1% среднего.
    constexpr double floor = 1e-2;
    for (std::size_t c = 2; c <= faces + 2; ++c) {
      const auto mean = conservative(padded[c], gamma);
      Vec* right = c - 2 < faces ? &leftQ[c-2] : nullptr;
      Vec* left = c >= 3 ? &rightQ[c-3] : nullptr;
      double theta = 1;
      for (Vec* edge : {left, right})
        if (edge) theta = std::min(theta, positiveFraction(mean, *edge, gamma, floor));
      if (left && right) {
        Vec inner;
        for (std::size_t m = 0; m < 3; ++m)
          inner[m] = (mean[m] - w * ((*left)[m] + (*right)[m])) / (1 - 2 * w);
        theta = std::min(theta, positiveFraction(mean, inner, gamma, floor));
      }
      if (theta < 1) {
        ++positivityFixes_;
        ++result.replacements;
        for (Vec* edge : {left, right})
          if (edge)
            for (std::size_t m = 0; m < 3; ++m) (*edge)[m] = mean[m] + theta * ((*edge)[m] - mean[m]);
      }
    }
  }
  // Шаг 5: решатель Римана принимает примитивные состояния.
  for (std::size_t f = 0; f < faces; ++f) {
    try {
      result.faces[f].left = gas.toPrimitive({leftQ[f][0], leftQ[f][1], leftQ[f][2]});
      result.faces[f].right = gas.toPrimitive({rightQ[f][0], rightQ[f][1], rightQ[f][2]});
    } catch (const std::exception& e) {
      throw std::runtime_error("reconstructed face " + std::to_string(f) + ": " + e.what());
    }
  }
  // У стенки внешнее состояние — зеркальное отражение внутреннего (u → -u).
  if (boundary == EulerBoundary::Reflective) {
    result.faces.front().left = mirrored(result.faces.front().right);
    result.faces.back().right = mirrored(result.faces.back().left);
  }
}
