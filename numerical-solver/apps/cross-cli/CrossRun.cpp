#include "../RunTiming.hpp"
#include "CrossRun.hpp"

#include "numerics/diagnostics/CrossMetrics.hpp"
#include "numerics/diagnostics/DensityMetrics.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace {
std::ofstream csv(const std::filesystem::path& path) {
  std::ofstream out;
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out.open(path);
  out << std::setprecision(17);
  return out;
}

struct Record {
  double time, dt, work, impulse;
  CrossBalance balance;
  CrossStep step;
};

void writeHistory(const std::filesystem::path& dir, const std::vector<Record>& history) {
  auto out = csv(dir / "diagnostics.csv");
  out << "t,dt,mass,momentum,impulse,momentum_residual,internal,kinetic,energy,work,"
         "energy_residual,min_v,min_rho,min_p,retries,iterations,residual\n";
  const auto& initial = history.front().balance;
  for (const auto& r : history) {
    const auto& b = r.balance;
    out << r.time << ',' << r.dt << ',' << b.mass << ',' << b.momentum << ',' << r.impulse << ','
        << b.momentum - initial.momentum - r.impulse << ',' << b.internal << ',' << b.kinetic << ','
        << b.energy() << ',' << r.work << ',' << b.energy() - initial.energy() - r.work << ','
        << b.minV << ',' << b.minRho << ',' << b.minP << ',' << r.step.retries << ','
        << r.step.iterations << ',' << r.step.residual << '\n';
  }
  out.close();
}

void writeState(const CrossConfig& c, const CrossStepper& stepper, const CrossState& s) {
  const auto u = stepper.velocitiesAtTime(s);
  auto nodes = csv(c.output / "nodes.csv");
  nodes << "node,x,u,t,u_stored,t_stored\n";
  const double tu = c.options.energy == CrossEnergy::Weighted ? s.time : s.time - 0.5 * s.dt;
  for (std::size_t j = 0; j < s.nodes.size(); ++j)
    nodes << j << ',' << s.nodes[j].x << ',' << u[j] << ',' << s.time << ',' << s.nodes[j].u << ','
          << tu << '\n';
  nodes.close();
  auto cells = csv(c.output / "cells.csv");
  cells << "cell,x_left,x_right,mass,v,rho,e,p,q\n";
  for (std::size_t i = 0; i < s.cells.size(); ++i) {
    const auto& a = s.cells[i];
    cells << i << ',' << s.nodes[i].x << ',' << s.nodes[i + 1].x << ',' << a.mass << ',' << a.v
          << ',' << a.rho << ',' << a.e << ',' << a.p << ',' << a.q << '\n';
  }
  cells.close();
}

struct Errors {
  double l1 = 0, linf = 0;
};

Errors writeProfile(const CrossConfig& c, const CrossStepper& stepper, const CrossState& s) {
  const auto& p = c.problem;
  const double dx = (p.xMax - p.xMin) / p.cells;
  const CartesianMesh<1> mesh({p.xMin}, {dx}, {p.cells});
  const auto profile = crossProfile(s, stepper, p, mesh);
  const ExactEulerRiemannSolver exact(p.gas.gamma());
  const auto solution = exact.solve(p.left, p.right);
  const auto ref = riemannDensityAverages(mesh, exact, p.left, p.right, p.discontinuity, s.time);
  auto out = csv(c.output / "profile.csv");
  out << "x,rho,u,p,rho_exact,u_exact,p_exact\n";
  Errors error;
  for (std::size_t i = 0; i < p.cells; ++i) {
    const double x = mesh.cellCenter(i)[0];
    const auto w = s.time > 0 ? exact.sample(solution, (x - p.discontinuity) / s.time)
                              : (x < p.discontinuity ? p.left : p.right);
    const auto& a = profile[i];
    const double d = std::abs(a.rho - ref[i]);
    error.l1 += dx * d;
    error.linf = std::max(error.linf, d);
    out << x << ',' << a.rho << ',' << a.u << ',' << a.p << ',' << ref[i] << ',' << w.velocity
        << ',' << w.pressure << '\n';
  }
  out.close();
  return error;
}
} // namespace

void runCross(const CrossConfig& c) {
  const auto& p = c.problem;
  const auto& opt = c.options;
  const CrossStepper stepper(p, opt);
  auto s = stepper.initialState();
  const auto initial = crossBalance(s, stepper);
  std::vector<Record> history{{0, 0, 0, 0, initial, {}}};
  double work = 0, impulse = 0, maxEnergy = 0, maxResidual = 0;
  unsigned maxIterations = 0;
  std::size_t retries = 0;
  std::string failure;
  const int threadsBefore = timing::processThreads();
  const auto start = std::chrono::steady_clock::now();
  try {
    while (s.time < c.endTime) {
      const auto step = stepper.advance(s, c.endTime);
      work += step.work;
      impulse += step.impulse;
      retries += step.retries;
      maxIterations = std::max(maxIterations, step.iterations);
      maxResidual = std::max(maxResidual, step.residual);
      const auto b = crossBalance(s, stepper);
      maxEnergy =
          std::max(maxEnergy, std::abs(b.energy() - initial.energy() - work) / initial.energy());
      history.push_back({s.time, s.dt, work, impulse, b, step});
    }
  } catch (const std::runtime_error& e) {
    failure = e.what();
  }
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  const int threadsAfter = timing::processThreads();
  std::filesystem::create_directories(c.output);
  auto timingFile = csv(c.output / "timing.txt");
  timing::report(timingFile, threadsBefore, threadsAfter);
  timingFile << "timing_includes_io=0\nintegration_seconds=" << seconds << '\n';
  timingFile.close();
  writeHistory(c.output, history);
  writeState(c, stepper, s);
  const auto err = writeProfile(c, stepper, s);
  auto out = csv(c.output / "summary.csv");
  out << "status,N,CFL,t_end,t,steps,cpu_s,energy_form,nu1,nu2,L1,Linf,retries,"
         "max_iterations,max_residual,max_energy_error,reason\n";
  out << (failure.empty() ? "ok" : "failed") << ',' << p.cells << ',' << opt.cfl << ',' << c.endTime
      << ',' << s.time << ',' << history.size() - 1 << ',' << seconds << ','
      << energyName(opt.energy) << ',' << opt.nu1 << ',' << opt.nu2 << ',' << err.l1 << ','
      << err.linf << ',' << retries << ',' << maxIterations << ',' << maxResidual << ','
      << maxEnergy << ',' << std::quoted(failure) << '\n';
  out.close();
  if (!failure.empty())
    throw std::runtime_error(failure + " at t=" + std::to_string(s.time));
}
