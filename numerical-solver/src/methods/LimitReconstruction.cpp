#include "numerics/methods/reconstruction/LimitReconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace reconstruction {
namespace {
// Утверждение 3 §15б: при любом старте хватает двух проходов с изменениями.
constexpr std::size_t maxSequentialPasses = 8;
// Одновременный наклон уменьшает поправку примерно вдвое за итерацию.
constexpr std::size_t maxSimultaneousPasses = 400;

struct Grid {
  const std::vector<double>& u;
  bool periodic;
  std::size_t size() const { return u.size(); }
  std::size_t prev(std::size_t i) const {
    return i ? i - 1 : (periodic ? u.size() - 1 : 0);
  }
  std::size_t next(std::size_t i) const {
    return i + 1 < u.size() ? i + 1 : (periodic ? 0 : i);
  }
  // Ячейки, приращения которых определяет процедура.
  std::size_t first() const { return periodic ? 0 : 1; }
  std::size_t last() const { return periodic ? u.size() : u.size() - 1; }
};

// Признак изменения сравнивается с допуском порядка округления, а не с нулём.
double tolerance(const Grid& g) {
  double scale = 0;
  for (std::size_t i = 0; i < g.size(); ++i)
    scale = std::max({scale, std::abs(g.u[i]), std::abs(g.u[g.next(i)] - g.u[i])});
  return 32 * std::numeric_limits<double>::epsilon() * scale;
}

/* Наклон ячейки до упора (15б.6) при заданных приращениях соседей.
 * Максимум с нулём нужен только при недопустимых соседних приращениях.
 */
double limited(const Grid& g, const std::vector<double>& s, std::size_t i) {
  const auto p = g.prev(i), q = g.next(i);
  const double left = g.u[i] - g.u[p], right = g.u[q] - g.u[i];
  if (left * right <= 0) return 0;
  const double m = std::min(2 * std::abs(left) - std::abs(s[p]),
                            2 * std::abs(right) - std::abs(s[q]));
  return std::copysign(std::max(0.0, m), right);
}
}  // namespace

const char* slopeStartName(SlopeStart start) {
  switch (start) {
    case SlopeStart::Zero: return "zero";
    case SlopeStart::Minmod: return "minmod";
    case SlopeStart::VanLeer: return "vanleer";
    case SlopeStart::ThirdOrder: return "third_order";
  }
  throw std::invalid_argument("Unknown slope start");
}

const char* slopeLimitName(SlopeLimit limit) {
  switch (limit) {
    case SlopeLimit::None: return "none";
    case SlopeLimit::Sequential: return "sequential";
    case SlopeLimit::Simultaneous: return "simultaneous";
  }
  throw std::invalid_argument("Unknown slope limit");
}

std::vector<double> startSlopes(const std::vector<double>& u, SlopeStart start, bool periodic) {
  if (u.size() < 3) throw std::invalid_argument("Limit reconstruction requires at least three cells");
  const Grid g{u, periodic};
  std::vector<double> s(u.size(), 0.0);
  if (start == SlopeStart::Zero) return s;
  // a_{i+1/2} — значение на грани по параболе через четыре средних (§15б.7).
  const auto face = [&](std::size_t i) {
    const auto q = g.next(i);
    return (7 * (u[i] + u[q]) - (u[g.prev(i)] + u[g.next(q)])) / 12;
  };
  for (std::size_t i = 0; i < u.size(); ++i) {
    const double a = u[i] - u[g.prev(i)], b = u[g.next(i)] - u[i];
    switch (start) {
      case SlopeStart::Minmod:
        s[i] = a * b <= 0 ? 0 : std::copysign(std::min(std::abs(a), std::abs(b)), b);
        break;
      case SlopeStart::VanLeer:
        s[i] = a * b <= 0 ? 0 : 2 * a * b / (a + b);
        break;
      case SlopeStart::ThirdOrder:
        s[i] = face(i) - face(g.prev(i));
        break;
      default:
        throw std::invalid_argument("Unknown slope start");
    }
  }
  return s;
}

// CHECK: SEMENOV_LIMIT
std::size_t limitSlopes(const std::vector<double>& u, std::vector<double>& s,
                        SlopeLimit limit, bool periodic) {
  if (u.size() < 3 || s.size() != u.size())
    throw std::invalid_argument("Limit reconstruction requires matching arrays of at least three cells");
  if (limit == SlopeLimit::None) return 0;
  const Grid g{u, periodic};
  const double tol = tolerance(g);
  if (!periodic) s.front() = s.back() = 0;
  std::size_t passes = 0;
  if (limit == SlopeLimit::Sequential) {
    // Проход слева направо; новое s_i сразу используется соседом справа.
    for (;;) {
      bool changed = false;
      for (std::size_t i = g.first(); i < g.last(); ++i) {
        const double value = limited(g, s, i);
        changed = changed || std::abs(value - s[i]) > tol;
        s[i] = value;
      }
      if (!changed) return passes;
      if (++passes > maxSequentialPasses)
        throw std::runtime_error("Sequential limit reconstruction did not settle");
    }
  }
  if (limit != SlopeLimit::Simultaneous) throw std::invalid_argument("Unknown slope limit");
  // (15б.8): предел S_i считается по прежним приращениям соседей,
  // и каждая ячейка проходит половину пути, чтобы соседи не заняли общий запас дважды.
  std::vector<double> next(s.size());
  for (;;) {
    double change = 0;
    next = s;
    for (std::size_t i = g.first(); i < g.last(); ++i) {
      next[i] = s[i] + 0.5 * (limited(g, s, i) - s[i]);
      change = std::max(change, std::abs(next[i] - s[i]));
    }
    s.swap(next);
    if (!(change > tol)) return passes;
    if (++passes > maxSimultaneousPasses)
      throw std::runtime_error("Simultaneous limit reconstruction did not converge");
  }
}

Slopes cellSlopes(const std::vector<double>& u, SlopeStart start, SlopeLimit limit, bool periodic) {
  Slopes result{startSlopes(u, start, periodic), 0};
  result.passes = limitSlopes(u, result.values, limit, periodic);
  return result;
}
}  // namespace reconstruction
