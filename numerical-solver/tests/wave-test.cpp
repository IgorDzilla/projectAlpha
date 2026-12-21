#include "WaveRun.hpp"
#include "numerics/core/BoundaryCondition.hpp"
#include "numerics/integrators/CentralWaveStepper.hpp"
#include "numerics/methods/CentralDifference.hpp"
#include "numerics/models/WaveEquation.hpp"
#include "numerics/problems/WaveProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

/*
 * Проверяет узловую схему, граничное условие и отказ от переменного dt.
 */
void checkArchitecture() {
  CartesianMesh<1> mesh({0.0}, {0.25}, {4});
  WaveEquation1D model(1.0);
  DirichletBoundary1D boundary([](double) { return 0.0; },
                                [](double) { return 0.0; });
  WaveProblem1D problem([](double x) { return x * (1.0 - x); },
                         [](double) { return 0.0; });
  auto initial = problem.initialState(mesh, model, boundary, 0.0, 0.1, true);
  if (initial.location() != FieldLocation::Node || initial.componentCount() != 3 ||
      initial.component(0).size() != 5)
    throw std::runtime_error("Wave fields are not nodal State components");
  ExplicitSolver<1> concrete(std::move(initial),
      std::make_unique<CentralDifference1D>(mesh, model, boundary),
      std::make_unique<CentralWaveStepper>(0.1), 0.1);
  Solver<1>& solver = concrete;
  solver.step(0.1);
  if (std::abs(solver.state().component(0)[2] - 0.24) > 1e-12 ||
      std::abs(solver.state().component(1)[2] + 0.1) > 1e-12)
    throw std::runtime_error("First central wave step is wrong");
  const auto before = solver.state().component(0)[2];
  try {
    solver.step(0.05);
    throw std::runtime_error("Variable wave step was accepted");
  } catch (const std::invalid_argument&) {
    if (solver.state().component(0)[2] != before)
      throw std::runtime_error("Rejected step changed the wave state");
  }
  solver.step(0.1);
  if (std::abs(solver.state().component(0)[2] - 0.21) > 1e-12)
    throw std::runtime_error("Second central wave step is wrong");

  DirichletBoundary1D moving([](double t) { return t; },
                              [](double) { return 0.0; });
  WaveProblem1D rest([](double) { return 0.0; },
                      [](double) { return 0.0; });
  auto movingInitial = rest.initialState(mesh, model, moving, 0.0, 0.1, true);
  ExplicitSolver<1> movingSolver(std::move(movingInitial),
      std::make_unique<CentralDifference1D>(mesh, model, moving),
      std::make_unique<CentralWaveStepper>(0.1), 0.1);
  movingSolver.step(0.1);
  if (std::abs(movingSolver.state().component(0)[0] - 0.1) > 1e-12 ||
      std::abs(movingSolver.state().component(1)[0] - 1.0) > 1e-12)
    throw std::runtime_error("Time-dependent Dirichlet boundary is wrong");
}

/*
 * Проверяет полный волновой запуск и сохранённый профиль стоячей волны.
 */
int main(int argc, char** argv) {
  if (argc != 3) return 2;
  checkArchitecture();
  const auto output = std::filesystem::path(argv[2]);
  std::filesystem::remove_all(output);
  const auto config = tomlprocessor::ConfigProcessor::parse_file(argv[1]);
  const auto result = runWave(config, output);
  if (result.steps != 200 || result.snapshots != 11) return 1;

  std::ifstream csv(output / "solution.csv");
  std::string line;
  std::getline(csv, line);
  if (line != "t,x,position,velocity") return 1;
  double position = 0.0;
  bool found = false;
  while (std::getline(csv, line)) {
    std::stringstream row(line);
    std::string t, x, u;
    std::getline(row, t, ',');
    std::getline(row, x, ',');
    std::getline(row, u, ',');
    if (std::abs(std::stod(t) - 1.0) < 1e-12 &&
        std::abs(std::stod(x) - 0.5) < 1e-12) {
      position = std::stod(u);
      found = true;
    }
  }
  // sin(pi*x) cos(pi*t) = -1 at x=0.5, t=1.
  if (!found || std::abs(position + 1.0) > 1e-3) return 1;
  return 0;
}
