#include "EulerRun.hpp"
#include "numerics/io/CsvResultWriter.hpp"
#include "numerics/core/Mesh.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>
#include <stdexcept>

namespace {
/* Записывает один срез уже найденного точного решения в выбранный момент.
 * Для tStart используется исходная ступенька, позже — sample() на луче S.
 */
void writeProfile(ResultWriter<1>& writer, const CartesianMesh<1>& mesh,
                  const EulerConfig& c,
                  const EulerEquations& gas, const ExactEulerRiemannSolver& solver,
                  const RiemannSolution& solution, double time) {
  // Это значения в центрах точек вывода (CellCenter), а не средние по ячейкам.
  // Число points меняет разрешение CSV, но не найденные решателем волны.
  State<1> profile(mesh, {"density", "momentum", "energy"}, time,
                   FieldLocation::CellCenter);
  for (std::size_t i = 0; i < c.points; ++i) {
    const double x = mesh.cellCenter(i)[0];
    // При tStart берём исходную ступеньку. Позже автомодельный луч S=(x-x0)/(t-t0)
    // передаётся в sample(), который выбирает нужную область решения.
    const EulerPrimitiveState w = time == c.tStart
        ? (x < c.discontinuity ? c.left : c.right)
        : solver.sample(solution, (x - c.discontinuity) / (time - c.tStart));
    const auto u = gas.toConservative(w);
    profile.component(0)[i] = u.density;
    profile.component(1)[i] = u.momentum;
    profile.component(2)[i] = u.energy;
  }
  writer.write(profile);
}
}

/* Решает исходный разрыв один раз и, если задан вывод, сохраняет профили.
 * Здесь нет цикла шагов времени: points определяет только точки выборки CSV.
 */
EulerRunResult runEuler(const EulerConfig& c) {
  if (!std::isfinite(c.tStart) || !std::isfinite(c.tEnd) || c.tEnd < c.tStart ||
      !std::isfinite(c.tEnd - c.tStart) || c.points == 0 ||
      !std::isfinite(c.xMin) || !std::isfinite(c.xMax) || c.xMax <= c.xMin ||
      !(c.discontinuity > c.xMin && c.discontinuity < c.xMax))
    throw std::invalid_argument("Invalid exact Riemann domain, time, or sample count");

  const EulerEquations gas(c.gamma);
  const ExactEulerRiemannSolver solver(c.gamma, c.exact);
  // Один раз решаем исходный разрыв. Все профили — выборки одного решения.
  const auto solution = solver.solve(c.left, c.right);
  if (!c.output) return {c.tEnd, 0, solution.pStar, solution.uStar};

  const CartesianMesh<1> mesh({c.xMin}, {(c.xMax - c.xMin) / c.points}, {c.points});
  // PointSamples заставляет writer писать индекс point, а не cell.
  CsvResultWriter writer(c.output->directory, c.gamma, c.output->fields,
                         CsvResultWriter::Representation::PointSamples);
  writeProfile(writer, mesh, c, gas, solver, solution, c.tStart);
  if (c.tEnd > c.tStart)
    writeProfile(writer, mesh, c, gas, solver, solution, c.tEnd);
  const std::size_t snapshots = writer.snapshots();

  std::ofstream meta(c.output->directory / "run.txt");
  meta.exceptions(std::ios::failbit | std::ios::badbit);
  meta.imbue(std::locale::classic());
  meta << std::setprecision(17)
       << "model=euler_1d\nmethod=exact_riemann\nrepresentation=point_samples\n"
       << "gamma=" << c.gamma << "\npoints=" << c.points
       << "\nx_min=" << c.xMin << "\nx_max=" << c.xMax
       << "\nx0=" << c.discontinuity
       << "\nt_start=" << c.tStart << "\nt_end=" << c.tEnd
       << "\nleft_rho=" << c.left.density << "\nleft_u=" << c.left.velocity
       << "\nleft_p=" << c.left.pressure
       << "\nright_rho=" << c.right.density << "\nright_u=" << c.right.velocity
       << "\nright_p=" << c.right.pressure
       << "\np_star=" << solution.pStar << "\nu_star=" << solution.uStar
       << "\nrho_star_left=" << solution.starLeft.density
       << "\nrho_star_right=" << solution.starRight.density
       << "\nleft_type=" << toString(solution.leftWave.type)
       << "\nleft_head=" << solution.leftWave.headSpeed
       << "\nleft_tail=" << solution.leftWave.tailSpeed
       << "\nright_type=" << toString(solution.rightWave.type)
       << "\nright_head=" << solution.rightWave.headSpeed
       << "\nright_tail=" << solution.rightWave.tailSpeed
       << "\ncontact=" << solution.contactSpeed
       << "\niterations=" << solution.iterations
       << "\nsnapshots=" << snapshots << "\nfinal_time=" << c.tEnd
       << "\nstatus=complete\n";
  meta.flush();
  return {c.tEnd, snapshots, solution.pStar, solution.uStar};
}
