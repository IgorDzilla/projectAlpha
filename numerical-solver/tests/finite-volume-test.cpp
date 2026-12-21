#include "FiniteVolumeRun.hpp"
#include "RiemannFluxFactory.hpp"
#include "config/EulerConfig.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/methods/schemes/HighOrderScheme.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

#include "numerics/methods/reconstruction/PrimitiveMinmod.hpp"

#include "numerics/diagnostics/DensityMetrics.hpp"

#include <array>
#include <iostream>

namespace {
/*
 * Прерывает тест, если проверяемое условие неверно.
 */
void check(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
/*
 * Сверяет два конечных числа с масштабируемым допуском.
 */
void near(double a,double b,const char* message,double tol=2e-10) {
  check(std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=tol*std::max({1.0,std::abs(a),std::abs(b)}),message);
}
/*
 * Проверяет, что некорректный сценарий завершается исключением.
 */
template<class F> void fails(F action) {
  bool failed=false;
  try { action(); } catch (const std::exception&) { failed=true; }
  check(failed,"expected failure");
}
/*
 * Интегрирует массу, импульс и энергию по всем ячейкам.
 */
std::array<double,3> integral(const State<1>& s) {
  std::array<double,3> result{};
  for (std::size_t c=0;c<3;++c)
    for (std::size_t i=0;i<s.mesh().cellCount();++i)
      result[c]+=s.component(c)[i]*s.mesh().cellVolume(i);
  return result;
}
/*
 * Проверяет точное усреднение исходного разрыва внутри ячейки.
 */
void projection() {
  const EulerEquations gas;
  const EulerPrimitiveState left{2,3,4},right{1,-2,1};
  const auto l=gas.toConservative(left),r=gas.toConservative(right);
  for (double x0 : {0.5,0.37}) {
    CartesianMesh<1> mesh({0},{0.25},{4});
    auto state=RiemannProblem1D(left,right,x0).initialState(mesh,2);
    const auto total=integral(state);
    near(total[0],x0*l.density+(1-x0)*r.density,"projection mass");
    near(total[1],x0*l.momentum+(1-x0)*r.momentum,"projection momentum");
    near(total[2],x0*l.energy+(1-x0)*r.energy,"projection energy");
    check(state.time()==2,"initial time");
    FiniteVolume op(mesh);
    op.validate(state);
  }
}
/*
 * Проверяет неизменность постоянного газа и неподвижного контакта.
 */
void constantAndContact() {
  for (std::size_t n : {std::size_t(1),std::size_t(10)}) {
    CartesianMesh<1> mesh({0},{1.0/n},{n});
    for (double velocity : {-4.0,0.0,4.0}) {
      const EulerPrimitiveState w{1.3,velocity,2.1};
      auto state=RiemannProblem1D(w,w,0.5).initialState(mesh);
      const auto initial=state;
      ExplicitSolver<1> solver(state,std::make_unique<FiniteVolume>(mesh),
                              std::make_unique<ExplicitEuler<1>>(),1.0);
      solver.run(0.1);
      for (std::size_t c=0;c<3;++c)
        for (std::size_t i=0;i<n;++i)
          near(solver.state().component(c)[i],initial.component(c)[i],"constant state changed");
    }
  }
  CartesianMesh<1> mesh({0},{0.05},{20});
  auto state=RiemannProblem1D({1,0,1},{0.125,0,1},0.5).initialState(mesh);
  const auto before=state;
  ExplicitSolver<1> solver(state,std::make_unique<FiniteVolume>(mesh),
                          std::make_unique<ExplicitEuler<1>>(),1);
  solver.run(0.15);
  for (std::size_t c=0;c<3;++c)
    for (std::size_t i=0;i<20;++i)
      near(solver.state().component(c)[i],before.component(c)[i],"stationary contact changed");
}
// На периодической сетке граничные потоки взаимно уничтожаются.
// CHECK: TEST_CONSERVATION
void periodicConservation(std::unique_ptr<EulerFaceScheme> scheme, const char* flux) {
  CartesianMesh<1> mesh({0}, {1.0/64}, {64});
  const auto initial = RiemannProblem1D({1,0.4,1}, {0.6,-0.1,0.5}, 0.5).initialState(mesh);
  const auto totals = integral(initial);
  auto op = std::make_unique<FiniteVolume>(mesh, makeRiemannFlux(flux, 1.4), 0.4,
                                           std::move(scheme), EulerBoundary::Periodic);
  const auto& diagnostics = *op;
  ExplicitSolver<1> solver(initial, std::move(op), std::make_unique<ExplicitEuler<1>>(), 1);
  std::size_t layers = 0;
  solver.run(0.1, [&](const State<1>& layer) {
    const auto sums = integral(layer);
    near(sums[0], totals[0], "periodic mass drift", 1e-12);
    near(sums[1], totals[1], "periodic momentum drift", 1e-12);
    near(sums[2], totals[2], "periodic total energy drift", 1e-12);
    ++layers;
  });
  check(solver.acceptedSteps() > 1 && layers == solver.acceptedSteps() + 1,
        "conservation must be checked at every step");
  check(diagnostics.riemannSolves() == mesh.cellCount() * solver.acceptedSteps(),
        "periodic interface counted twice");
  check(std::abs(solver.state().component(0)[32] - initial.component(0)[32]) > 1e-6,
        "periodic test profile did not evolve");
}

/*
 * Проверяет CFL, баланс граничных потоков и отсутствие устаревшего кэша.
 */
void balanceAndCache(const EulerConfig& config) {
  const double dx=(config.xMax-config.xMin)/40;
  CartesianMesh<1> mesh({config.xMin},{dx},{40});
  auto state=RiemannProblem1D(config.left,config.right,config.discontinuity,config.gamma)
      .initialState(mesh,config.tStart);
  const EulerEquations gas(config.gamma);
  FiniteVolume op(mesh,config.gamma,0.4,config.exact);
  const double limit=op.maxExplicitEulerStep(state);
  double maximum=0;
  for (std::size_t i=0;i<40;++i) {
    auto w=gas.toPrimitive(eulerCell(state,i));
    maximum=std::max(maximum,std::abs(w.velocity)+gas.soundSpeed(w));
  }
  near(limit,0.4*dx/maximum,"CFL bound");
  const auto before=integral(state);
  const auto leftFlux=gas.physicalFlux(gas.toPrimitive(eulerCell(state,0)));
  const auto rightFlux=gas.physicalFlux(gas.toPrimitive(eulerCell(state,39)));
  ExplicitEuler<1> euler;
  auto next=state;
  next.replaceFields(euler.advance(state,op,limit));
  const auto after=integral(next);
  const std::array<double,3> boundary{{leftFlux.mass-rightFlux.mass,leftFlux.momentum-rightFlux.momentum,leftFlux.energy-rightFlux.energy}};
  for (std::size_t c=0;c<3;++c) near(after[c]-before[c],limit*boundary[c],"boundary conservation balance");
  near(integral(state)[0],before[0],"input state changed");
  // Меняем значения того же State без изменения адреса и времени.
  auto fast=RiemannProblem1D({1,100,1},{1,100,1},config.discontinuity,config.gamma)
      .initialState(mesh,config.tStart);
  state.replaceFields(fast.fields());
  check(op.maxExplicitEulerStep(state)<limit,"stale cached CFL");
  auto rates=state.makeFields();
  op.evaluate(state,rates);
  for (const auto& field : rates)
    for (std::size_t i=0;i<40;++i) near(field[i],0,"stale cached flux");
  auto wrong=state.makeFields(); wrong.pop_back();
  fails([&]{op.evaluate(state,wrong);});
  fails([&]{euler.advance(state,op,2*op.maxExplicitEulerStep(state));});
  state.component(2)[3]=-1;
  fails([&]{op.maxExplicitEulerStep(state);});
  fails([&]{FiniteVolume bad(mesh,1.4,0.0);});
  CartesianMesh<1> other({config.xMin},{dx},{40});
  fails([&]{op.validate(RiemannProblem1D(config.left,config.right,config.discontinuity,config.gamma).initialState(other));});
  State<1> nodes(mesh,{"density","momentum","energy"},0,FieldLocation::Node);
  fails([&]{op.validate(nodes);});
}
/*
 * Проверяет средние точной плотности, ошибку и полную вариацию.
 */
void densityMetricsTest() {
  // Движущийся контакт на области длиной 2. После смещения x=0.8
  // точное среднее второй ячейки равно 2.2, а значение в центре равно 3.
  CartesianMesh<1> mesh({0},{0.5},{4});
  const EulerPrimitiveState left{3,1,1}, right{1,1,1};
  const ExactEulerRiemannSolver exact;
  const auto initial=riemannDensityAverages(mesh,exact,left,right,0.6,0);
  near(initial[1],1.4,"initial mixed cell");
  const auto reference=riemannDensityAverages(mesh,exact,left,right,0.6,0.2);
  near(reference[1],2.2,"moving contact cell average");
  Field<double,1> density(mesh);
  density[0]=2.8; density[1]=2.1; density[2]=1.2; density[3]=1.2;
  const auto m=compareDensity(density,reference);
  near(m.epsilonN,0.175,"mean absolute density error");
  near(m.linf,0.2,"maximum absolute density error");
  near(m.tvNumerical,1.6,"numerical variation");
  near(m.tvExact,2,"reference variation");
  near(m.tvPlus(),-0.4,"signed excess variation");
  density[2]=0.1;
  check(compareDensity(density,reference).tvPlus()>0,"extra extremum increases TV");
}
/*
 * Выполняет полный расчёт Сода и возвращает ошибку плотности для n ячеек.
 */
double sodError(const EulerConfig& config, std::size_t n) {
  CartesianMesh<1> mesh({config.xMin},{(config.xMax-config.xMin)/n},{n});
  auto state=RiemannProblem1D(config.left,config.right,config.discontinuity,config.gamma)
      .initialState(mesh,config.tStart);
  ExplicitSolver<1> solver(state,std::make_unique<FiniteVolume>(mesh,config.gamma,0.4,config.exact),
                          std::make_unique<ExplicitEuler<1>>(),std::numeric_limits<double>::max());
  solver.run(config.tEnd);
  check(solver.state().time()==config.tEnd,"final time not exact");
  const ExactEulerRiemannSolver exact(config.gamma,config.exact);
  const auto reference=riemannDensityAverages(mesh,exact,config.left,config.right,
      config.discontinuity,config.tEnd-config.tStart);
  const double error=compareDensity(solver.state().component(0),reference).epsilonN;
  std::cout << "Sod cells=" << n << " density L1=" << error << '\n';
  return error;
}
/*
 * Сверяет состояния граней трёх схем и периодический баланс.
 */
void checkSchemes() {
  const EulerEquations gas;
  const EulerPrimitiveState a{1.5,0.5,1}, b{2,1,2}, c{2.5,1.5,3};
  const std::vector<EulerPrimitiveState> padded{a,a,b,c,c};
  const GodunovScheme first;
  const GodunovKolganScheme kolgan;
  const GodunovKolganRodionovScheme rodionov;
  auto checkRight = [&](const EulerFaceScheme& scheme, double dt, EulerPrimitiveState expected) {
    const auto result = scheme.prepare(padded, EulerBoundary::Transmissive, gas, 1, dt);
    const auto right = result.faces.at(2).left;
    near(right.density, expected.density, "right edge density");
    near(right.velocity, expected.velocity, "right edge velocity");
    near(right.pressure, expected.pressure, "right edge pressure");
    check(result.replacements == 0, "unexpected fallback");
  };
  checkRight(first, 0.125, b);
  checkRight(kolgan, 0.125, {2.25,1.25,2.5});
  // (15а.15–17) для среднего (2,1,2) и приращения (1/2,1/2,1).
  checkRight(rodionov, 0.125, {69./32,1095./928,2785807./1187840});
  checkRight(rodionov, 0.0625, {141./64,2375./1952,12110863./4997120});
  // Минимальный буфер: одна физическая ячейка и по одной фиктивной с краёв.
  const auto single = first.prepare({a,b,c}, EulerBoundary::Transmissive, gas, 1, 0.1);
  check(single.faces.size() == 2, "one cell must have two faces");
  near(single.faces[0].left.density, a.density, "left ghost state");
  near(single.faces[0].right.density, b.density, "one-cell left edge");
  near(single.faces[1].left.density, b.density, "one-cell right edge");
  near(single.faces[1].right.density, c.density, "right ghost state");
  // На разрыве ограничитель обнуляет наклоны по обеим сторонам.
  const std::vector<EulerPrimitiveState> jump{a,a,c,c};
  for (const EulerFaceScheme* scheme : std::array<const EulerFaceScheme*,3>{&first,&kolgan,&rodionov}) {
    const auto faces = scheme->prepare(jump, EulerBoundary::Transmissive, gas, 1, 0.1);
    for (const auto& item : {std::make_pair(faces.faces[1].left, a),
                             std::make_pair(faces.faces[1].right, c)}) {
      near(item.first.density,item.second.density,"zero slope density");
      near(item.first.velocity,item.second.velocity,"zero slope velocity");
      near(item.first.pressure,item.second.pressure,"zero slope pressure");
    }
  }
  std::size_t replacements = 0;
  const auto fallback = reconstruction::edge(b,{6,1,0},-0.5,replacements);
  check(replacements == 1 && fallback.density == b.density && fallback.velocity == b.velocity,
        "nonpositive reconstructed density must replace the whole edge");
  for (auto boundary : {EulerBoundary::Transmissive, EulerBoundary::Periodic}) {
    CartesianMesh<1> mesh({0},{1},{4});
    State<1> initial(mesh, {"density","momentum","energy"}, 0, FieldLocation::CellAverage);
    for (std::size_t i=0; i<4; ++i) {
      const auto u=gas.toConservative({1.0+i,1,1});
      initial.component(0)[i]=u.density;
      initial.component(1)[i]=u.momentum;
      initial.component(2)[i]=u.energy;
    }
    auto op=std::make_unique<FiniteVolume>(mesh,1.4,0.45,ExactRiemannOptions{},
                                          std::make_unique<GodunovKolganRodionovScheme>(),boundary);
    ExplicitSolver<1> solver(initial,std::move(op),std::make_unique<ExplicitEuler<1>>(),1);
    check(solver.maxTimeStep()>0.1,"test needs a shortened step");
    solver.run(0.1);
    near(solver.state().component(0)[1],1.855,"predictor ignored shortened dt");
    near(solver.state().component(0)[0],boundary == EulerBoundary::Periodic ? 1.3 : 1.0,
         "incorrect boundary flux");
    if (boundary == EulerBoundary::Periodic)
      for (std::size_t k=0;k<3;++k)
        near(integral(solver.state())[k],integral(initial)[k],"periodic conservation");
  }
}
void checkPairedFallback() {
  // При постоянной плотности minmod даёт |Δ(ρu)| = 1 и ΔE = 0.
  // На краю с |u| = 1.5 кинетическая энергия 1.125 превышает полную E = 0.6.
  const EulerPrimitiveState a{1, 0, 0.4}, b{1, 1, 0.04}, c{1, 2, 0.04};
  const GodunovKolganScheme gk(1, EulerReconstruction::Conservative);
  const GodunovKolganRodionovScheme gkr(1, EulerReconstruction::Conservative);
  for (const EulerFaceScheme* scheme : std::array<const EulerFaceScheme*,2>{&gk, &gkr}) {
    for (bool reverse : {false, true}) {
      const auto result = scheme->prepare({reverse ? c : a, b, reverse ? a : c},
          EulerBoundary::Transmissive, EulerEquations{}, 1, 0.1);
      check(result.replacements > 0, "missing one-sided pressure rejection");
      for (const auto& w : {result.faces[0].right, result.faces[1].left}) {
        near(w.density, b.density, "fallback changed density");
        near(w.velocity, b.velocity, "fallback retained a one-sided slope");
        near(w.pressure, b.pressure, "fallback changed pressure");
      }
    }
  }
}

void checkToro2() {
  EulerConfig config;
  config.left = {1, -2, 0.4};
  config.right = {1, 2, 0.4};
  config.tEnd = 0.15;
  for (const auto* scheme : {"godunov_kolgan", "godunov_kolgan_rodionov"}) {
    config.grid = EulerGridConfig{200, 0.45, scheme, "transmissive"};
    for (auto mode : {EulerReconstruction::Primitive, EulerReconstruction::Conservative,
                      EulerReconstruction::Characteristic}) {
      const auto result = runFiniteVolume(config, {false, 1.0, mode});
      check(result.finalTime == config.tEnd, "Toro 2 did not reach tEnd");
      check(result.densityMetrics && result.densityMetrics->epsilonN < 0.02,
            "Toro 2 density error");
      check(result.riemannSolves == result.expectedRiemannSolves &&
            result.physicalFluxEvaluations == result.expectedPhysicalFluxEvaluations,
            "Toro 2 operation count mismatch");
    }
  }
}

void checkReconstructionVariants() {
  const EulerEquations gas;
  const EulerPrimitiveState center{2, 0.3, 2/1.4};
  const EulerPrimitiveState prev{1.91, 0.29, center.pressure-0.06};
  const EulerPrimitiveState next{2.04, 0.285, center.pressure+0.05};
  const auto delta = reconstruction::limitedIncrement(prev, center, next, gas,
      EulerReconstruction::Characteristic, 1);
  near(delta[0], 0.03, "characteristic density increment");
  near(delta[1], -0.005, "characteristic velocity increment");
  near(delta[2], 0.03, "characteristic pressure increment");

  const auto q = gas.toConservative(center);
  const reconstruction::Increment dq{0.1, 0.04, 0.2};
  const auto p = gas.toPrimitive({q.density-dq[0],q.momentum-dq[1],q.energy-dq[2]});
  const auto n = gas.toPrimitive({q.density+dq[0],q.momentum+dq[1],q.energy+dq[2]});
  const auto limited = reconstruction::limitedIncrement(p,center,n,gas,
      EulerReconstruction::Conservative,1);
  std::size_t replacements=0;
  const auto l = gas.toConservative(reconstruction::reconstructedEdge(center,limited,-0.5,
      gas,EulerReconstruction::Conservative,replacements));
  const auto r = gas.toConservative(reconstruction::reconstructedEdge(center,limited,0.5,
      gas,EulerReconstruction::Conservative,replacements));
  near((l.density+r.density)/2,q.density,"conservative reconstruction mean density");
  near((l.momentum+r.momentum)/2,q.momentum,"conservative reconstruction mean momentum");
  near((l.energy+r.energy)/2,q.energy,"conservative reconstruction mean energy");
  near(r.energy-l.energy,0.2,"conservative reconstruction energy increment");
  const auto fallback = reconstruction::reconstructedEdge(center,{0,20,0},0.5,gas,
      EulerReconstruction::Conservative,replacements);
  check(replacements==1,"conservative negative pressure fallback missing");
  near(fallback.pressure,center.pressure,"conservative fallback changed pressure");

  CartesianMesh<1> mesh({0},{1./40},{40});
  State<1> initial(mesh,{"density","momentum","energy"},0,FieldLocation::CellAverage);
  for (std::size_t i=0;i<40;++i) {
    const double phase=2*std::acos(-1.)*(i+0.5)/40;
    const auto u=gas.toConservative({1+0.1*std::sin(phase),0.3+0.1*std::cos(phase),
                                    1+0.05*std::sin(2*phase)});
    initial.component(0)[i]=u.density;
    initial.component(1)[i]=u.momentum;
    initial.component(2)[i]=u.energy;
  }
  for (auto variables : {EulerReconstruction::Primitive,EulerReconstruction::Conservative,
                         EulerReconstruction::Characteristic}) {
    for (bool predictor : {false,true}) {
      std::unique_ptr<EulerFaceScheme> scheme;
      if (predictor) scheme=std::make_unique<GodunovKolganRodionovScheme>(1,variables);
      else scheme=std::make_unique<GodunovKolganScheme>(1,variables);
      ExplicitSolver<1> solver(initial,std::make_unique<FiniteVolume>(mesh,1.4,0.4,
          ExactRiemannOptions{},std::move(scheme),EulerBoundary::Periodic),
          std::make_unique<ExplicitEuler<1>>(),1);
      solver.run(0.1);
      for (std::size_t k=0;k<3;++k)
        near(integral(solver.state())[k],integral(initial)[k],"reconstruction periodic conservation");
      for (std::size_t i=0;i<40;++i) gas.toPrimitive(eulerCell(solver.state(),i));
    }
  }
}
/*
 * Проверяет, что сбой потока не изменяет последний принятый слой.
 */
void failureIsAtomic(const EulerConfig& config) {
  CartesianMesh<1> mesh({config.xMin},{(config.xMax-config.xMin)/config.points},{config.points});
  auto opts=config.exact; opts.maxIterations=1;
  auto state=RiemannProblem1D(config.left,config.right,config.discontinuity,config.gamma)
      .initialState(mesh,config.tStart);
  ExplicitSolver<1> solver(state,std::make_unique<FiniteVolume>(mesh,config.gamma,0.4,opts),
                          std::make_unique<ExplicitEuler<1>>(),1);
  fails([&]{solver.run(config.tEnd);});
  check(solver.state().time()==config.tStart,"failed solve advanced time");
  for (std::size_t c=0;c<3;++c)
    for (std::size_t i=0;i<config.points;++i)
      near(solver.state().component(c)[i],state.component(c)[i],"failed solve changed state");
}
}
/*
 * Запускает локальные проверки и сравнение ошибок на двух сетках Сода.
 */
int main(int argc, char** argv) {
  try {
    check(argc==2,"expected Sod TOML path");
    const auto config=readEulerConfig(argv[1]);
    check(config.tEnd>config.tStart && config.points>=2,"refinement requires positive duration and at least two cells");
    // Прямые проверки компонентов: начальное усреднение, диагностика,
    // реконструкция граней, неизменные состояния и баланс потоков.
    projection(); densityMetricsTest(); checkSchemes(); checkReconstructionVariants();
    checkPairedFallback(); checkToro2();
    constantAndContact(); balanceAndCache(config); failureIsAtomic(config);
    for (const char* flux : {"exact", "roe", "roe_nofix", "hllc"}) {
      periodicConservation(std::make_unique<GodunovScheme>(), flux);
      periodicConservation(std::make_unique<GodunovKolganScheme>(), flux);
      periodicConservation(std::make_unique<GodunovKolganRodionovScheme>(), flux);
      periodicConservation(std::make_unique<SemenovScheme>(), flux);
      periodicConservation(std::make_unique<HighOrderScheme>(HighOrderKind::Eno3), flux);
      periodicConservation(std::make_unique<HighOrderScheme>(HighOrderKind::Weno5), flux);
    }
    // Полный расчёт Сода на двух сетках проходит через ExplicitSolver.run().
    // Ошибка плотности на более мелкой сетке должна уменьшиться.
    const double coarse=sodError(config,config.points/2), fine=sodError(config,config.points);
    check(fine<0.85*coarse && fine<0.02,"Sod refinement failed");
    std::cout << "Finite volume checks passed\n";
  } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
