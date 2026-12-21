#pragma once

#include <cstddef>
#include <vector>

// На явном шаге u относится к t - dt/2. Для схемы с весами u задана в t.
struct CrossNode {
  double x, u;
};

struct CrossCell {
  double mass, v, rho, e, p, q;
  double pressure() const { return p + q; }
};

struct CrossState {
  std::vector<CrossNode> nodes;
  std::vector<CrossCell> cells;
  double time = 0, dt = 0;

  double nodeMass(std::size_t j) const {
    return 0.5 * ((j ? cells[j - 1].mass : 0) + (j < cells.size() ? cells[j].mass : 0));
  }
};
