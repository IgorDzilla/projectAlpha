#include "numerics/integrators/CavityStepper.hpp"

#include <algorithm>
#include <limits>

#include "numerics/methods/MacCormackStages.hpp"

namespace {
CavityOptions checked(CavityOptions o) {
  if (o.nx < 5 || o.ny < 5)
    throw std::invalid_argument("Cavity requires at least 5 nodes per axis");
  for (double x : {o.reynolds, o.mach, o.initialDensity, o.cfl})
    if (!std::isfinite(x) || x <= 0)
      throw std::invalid_argument("Re, Ma, density and CFL must be positive and finite");
  if (o.cfl > 1 || !std::isfinite(o.lidVelocity))
    throw std::invalid_argument("Invalid CFL or lid velocity");
  return o;
}
}  // namespace

CavityStepper::CavityStepper(CavityOptions o)
    : opt_(checked(o)),
      mesh_({0, 0}, {1.0 / (o.nx - 1), 1.0 / (o.ny - 1)}, {o.nx - 1, o.ny - 1}),
      current_(mesh_, {"density", "momentum_x", "momentum_y"}, 0, FieldLocation::Node),
      star_(current_),
      next_(current_),
      u_(mesh_.nodeCount()),
      v_(u_.size()),
      xx_(u_.size()),
      xy_(u_.size()),
      yy_(u_.size()) {
  // При неподвижной крышке сохраняем единичный масштаб скорости для теста покоя.
  const double speed = o.lidVelocity == 0 ? 1 : std::abs(o.lidVelocity);
  c_ = speed / o.mach;
  mu_ = o.initialDensity * speed / o.reynolds;
  if (!(c_ > 0 && mu_ > 0 && c_ * c_ * o.initialDensity > 0 &&
        std::isfinite(c_ * c_ * o.initialDensity) && std::isfinite(mu_)))
    throw std::invalid_argument("Invalid sound speed or dynamic viscosity");
  current_.component(0).fill(o.initialDensity);
  for (std::size_t i = 1; i + 1 < o.nx; ++i)
    current_.component(1)[(o.ny - 1) * o.nx + i] = o.initialDensity * o.lidVelocity;
  validate(current_, "initial");
}

void CavityStepper::validate(const State<2>& s, const char* stage) const {
  const auto& r = s.component(0);
  const auto& a = s.component(1);
  const auto& b = s.component(2);
  for (std::size_t k = 0; k < r.size(); ++k)
    if (!(r[k] > 0 && std::isfinite(r[k]) && std::isfinite(a[k]) && std::isfinite(b[k])))
      throw std::runtime_error(std::string(stage) + " invalid state at (" +
                               std::to_string(k % opt_.nx) + "," + std::to_string(k / opt_.nx) +
                               "), t=" + std::to_string(current_.time()));
}

// CHECK: CFL_2D
double CavityStepper::timeStep() const {
  const double x = 1 / mesh_.step()[0], y = 1 / mesh_.step()[1], hInv = std::hypot(x, y);
  const auto& r = current_.component(0);
  const auto& a = current_.component(1);
  const auto& b = current_.component(2);
  double limit = 0;
  // (23.9), Re_delta = c / (nu * hypot(1/dx,1/dy)), nu = mu/rho.
  for (std::size_t k = 0; k < r.size(); ++k) {
    double inv = 1 / r[k];
    double wave = (std::abs(a[k]) * x + std::abs(b[k]) * y) * inv + c_ * hInv;
    limit = std::max(limit, wave * (1 + 2 * mu_ * inv * hInv / c_));
  }
  const double dt = opt_.cfl / limit;
  if (!(dt > 0 && std::isfinite(dt)))
    throw std::runtime_error("Cavity CFL time step cannot be represented");
  return dt;
}

void CavityStepper::stage(const State<2>& in, State<2>& out, double dt, bool forward,
                          bool correct) {
  const auto& r = in.component(0);
  const auto& a = in.component(1);
  const auto& b = in.component(2);
  for (std::size_t k = 0; k < r.size(); ++k) {
    const double inv = 1 / r[k], p = c_ * c_ * r[k];
    u_[k] = a[k] * inv;
    v_[k] = b[k] * inv;
    xx_[k] = a[k] * u_[k] + p;
    xy_[k] = a[k] * v_[k];
    yy_[k] = b[k] * v_[k] + p;
  }
  const std::size_t n = opt_.nx;
  const double x = 1 / mesh_.step()[0], y = 1 / mesh_.step()[1];
  const double dx = forward ? x : -x, dy = forward ? y : -y;
  const auto& r0 = current_.component(0);
  const auto& a0 = current_.component(1);
  const auto& b0 = current_.component(2);
  auto& rho = out.component(0);
  auto& mx = out.component(1);
  auto& my = out.component(2);
  for (std::size_t j = 1; j + 1 < opt_.ny; ++j) {
    for (std::size_t k = j * n + 1; k < (j + 1) * n - 1; ++k) {
      const auto i1 = forward ? k + 1 : k - 1, j1 = forward ? k + n : k - n;
      // Центральные вторые и смешанные производные (23.7) на текущей стадии.
      auto update = [&](double old, double value, const auto& f, const auto& g, double source) {
        return maccormack::update(old, value, dt, dx * (f[i1] - f[k]), dy * (g[j1] - g[k]), source,
                                  correct);
      };
      rho[k] = update(r0[k], r[k], a, b, 0);
      mx[k] =
          update(a0[k], a[k], xx_, xy_, mu_ * maccormack::viscous(u_, v_, k, n, x, y, 4. / 3, 1));
      my[k] =
          update(b0[k], b[k], xy_, yy_, mu_ * maccormack::viscous(v_, u_, k, n, x, y, 1, 4. / 3));
    }
  }
  walls(in, out, dt, correct);
  validate(out, correct ? "corrector" : "predictor");
}

void CavityStepper::walls(const State<2>& in, State<2>& out, double dt, bool correct) {
  const auto n = opt_.nx, top = (opt_.ny - 1) * n;
  const auto& r = in.component(0);
  const auto& r0 = current_.component(0);
  const auto& a = in.component(1);
  const auto& b = in.component(2);
  auto& rho = out.component(0);
  auto& mx = out.component(1);
  auto& my = out.component(2);
  const double x = .5 / mesh_.step()[0], y = .5 / mesh_.step()[1];
  // Односторонняя производная нормального потока второго порядка (23.19).
  auto wall = [&](std::size_t k, double divergence, double speed = 0) {
    const double trial = r[k] - dt * divergence;
    rho[k] = correct ? .5 * (r0[k] + trial) : trial;
    mx[k] = speed * rho[k];
    my[k] = 0;
  };
  for (std::size_t i = 1; i + 1 < n; ++i) {
    wall(i, y * (4 * b[i + n] - b[i + 2 * n]));
    auto k = top + i;
    // Вдоль открытой части крышки u постоянно. Не дифференцируем скачок u в углу.
    wall(k, y * (b[k - 2 * n] - 4 * b[k - n]) + opt_.lidVelocity * x * (r[k + 1] - r[k - 1]),
         opt_.lidVelocity);
  }
  for (std::size_t j = 1; j + 1 < opt_.ny; ++j) {
    auto k = j * n;
    wall(k, x * (4 * a[k + 1] - a[k + 2]));
    k += n - 1;
    wall(k, x * (a[k - 2] - 4 * a[k - 1]));
  }
  // Неподвижные углы. Плотность усредняем по соседним стенкам.
  for (auto k : {std::size_t(0), n - 1, top, top + n - 1}) {
    rho[k] = .5 * (rho[k % n == 0 ? k + 1 : k - 1] + rho[k < top ? k + n : k - n]);
    mx[k] = my[k] = 0;
  }
}

double CavityStepper::advance(double endTime) {
  const double t = current_.time(), remaining = endTime - t;
  const double dt = std::min(timeStep(), remaining);
  if (!std::isfinite(endTime) || !std::isfinite(dt) || !(t + dt > t))
    throw std::invalid_argument("Cavity step must advance finite time");
  const bool forward = maccormack::forward(opt_.alternate, steps_);
  stage(current_, star_, dt, forward, false);
  stage(star_, next_, dt, !forward, true);
  next_.setTime(dt == remaining ? endTime : t + dt);
  std::swap(current_, next_);
  ++steps_;
  return dt;
}

CavityMetrics CavityStepper::metrics() const {
  CavityMetrics m;
  m.minDensity = std::numeric_limits<double>::infinity();
  const auto& r = current_.component(0);
  const auto& a = current_.component(1);
  const auto& b = current_.component(2);
  for (std::size_t j = 0; j < opt_.ny; ++j)
    for (std::size_t i = 0; i < opt_.nx; ++i) {
      const auto k = j * opt_.nx + i;
      const double weight = (i == 0 || i + 1 == opt_.nx ? .5 : 1) *
                            (j == 0 || j + 1 == opt_.ny ? .5 : 1) * mesh_.step()[0] *
                            mesh_.step()[1];
      const double speed = std::hypot(a[k], b[k]) / r[k];
      m.mass += weight * r[k];
      m.kinetic += .5 * weight * r[k] * speed * speed;
      m.speed = std::max(m.speed, speed);
      m.minDensity = std::min(m.minDensity, r[k]);
      m.maxDensity = std::max(m.maxDensity, r[k]);
    }
  return m;
}
