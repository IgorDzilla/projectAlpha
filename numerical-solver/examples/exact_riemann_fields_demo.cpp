#include "ExactRiemannFieldSampler.hpp"
#include "numerics/core/Mesh.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

/*
 * Показывает выборку точного решения в центрах и узлах одной сетки.
 */
int main() {
  // У Mesh есть ячейки, но здесь они служат только источником координат.
  CartesianMesh<1> mesh({0.0}, {0.005}, {200});
  ExactRiemannFieldSampler sampler({1.0, 0.0, 1.0},
                                    {0.125, 0.0, 0.1}, 1.4, 0.5);

  const State<1> initialNodes = sampler.sample(mesh, 0.0, FieldLocation::Node);
  const State<1> centers = sampler.sample(mesh, 0.25);
  const State<1> nodes = sampler.sample(mesh, 0.25, FieldLocation::Node);

  const Field<double, 1>& density = centers.component(0);
  const Field<double, 1>& velocity = centers.component(1);
  const Field<double, 1>& pressure = centers.component(2);

  if (density.size() != 200 || nodes.component(0).size() != 201 ||
      density.location() != FieldLocation::CellCenter ||
      initialNodes.component(0)[100] != 0.125 ||
      std::abs(nodes.component(0)[100] - sampler.solution().starLeft.density) > 1e-12 ||
      std::abs(sampler.solution().pStar - 0.303130178) > 1e-8)
    throw std::runtime_error("Unexpected exact Riemann field sample");

  bool rejectedAverage = false;
  try { sampler.sample(mesh, 0.25, FieldLocation::CellAverage); }
  catch (const std::invalid_argument&) { rejectedAverage = true; }
  if (!rejectedAverage)
    throw std::runtime_error("A point sample was mislabeled as a cell average");

  std::cout << std::setprecision(10)
            << "p*=" << sampler.solution().pStar
            << ", u*=" << sampler.solution().uStar << '\n'
            << "center points=" << density.size()
            << ", nodes=" << nodes.component(0).size() << '\n'
            << "x,rho,u,p at t=0.25\n";
  for (std::size_t i : {std::size_t{50}, std::size_t{100}, std::size_t{150}})
    std::cout << mesh.cellCenter(i)[0] << ',' << density[i] << ','
              << velocity[i] << ',' << pressure[i] << '\n';
}
