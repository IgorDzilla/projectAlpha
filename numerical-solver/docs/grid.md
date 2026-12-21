# Сетка, потоки и интегрирование

[Карта модулей](README.md) · [Газовая модель](riemann.md) · [Выходные файлы](results.md)

На неподвижной сетке можно решить [задачу переноса](#линейный-перенос) с одним полем средних.
В библиотеке `numerics` есть два способа представить одномерное течение газа.
При [неподвижной сетке](#сетка-и-состояние) через границы ячеек перетекает масса.
В [лагранжевой схеме](#подвижная-сетка) масса ячейки фиксирована, а её границы движутся с газом.

## Сетка и состояние

| Тип | Что хранит и предоставляет |
| --- | --- |
| [`Mesh<Dim>`, `CartesianMesh<Dim>`](../include/numerics/core/Mesh.hpp) | Геометрия. Через интерфейс доступны количество, координаты и объёмы ячеек, а также узлы. Декартова реализация задаётся началом, шагом и числом ячеек по осям, переводит многомерный индекс в линейный и обратно. |
| [`Field<T, Dim>`](../include/numerics/core/Field.hpp) | Один массив значений на сетке. `FieldLocation` различает значения в узлах, значения в центрах и средние по ячейкам. В 1D для N ячеек и N+1 узла это разные размеры массива. |
| [`State<Dim>`](../include/numerics/core/State.hpp) | Время и набор именованных полей одной сетки и одного размещения. `component(i)` даёт поле, `makeFields()` создаёт совместимые буферы, `replaceFields()` принимает совместимый набор. |

Поля и состояние хранят ссылку на геометрию через указатель. Создавай сетку раньше зависимых объектов и сохраняй её до конца расчёта. Копия состояния копирует значения полей и продолжает ссылаться на ту же сетку. В газовом операторе используются три массива средних по ячейкам в порядке `density, momentum, energy`.

## Начальные данные

[`RiemannProblem1D`](../include/numerics/problems/RiemannProblem1D.hpp) получает левое и правое примитивные состояния, `x0` и γ. `initialState(mesh, time)` возвращает `State<1>` со средними консервативными величинами. Когда разрыв проходит через ячейку, вес каждого исходного состояния равен доле длины ячейки с соответствующей стороны. Усреднение консервативное. Например, для импульса усредняется `ρu`.

[`TransportProblem1D`](../src/problems/TransportProblem1D.cpp#L40) получает функцию начального профиля и точки смены формул.
Метод `initialState(mesh, time)` присваивает заданное время исходному профилю.
Для точного решения через `exactAverage(mesh, model, elapsed)` передавайте разность времён `elapsed = t − t₀`.

## Пространственный оператор

[`FiniteVolume`](../include/numerics/methods/FiniteVolume.hpp) рассчитывает шаг по примитивным переменным в физических ячейках. Для реконструкции оператор добавляет по одной фиктивной ячейке с каждого края и заполняет их по заданным граничным условиям.

```text
Δt_CFL = CFL · Δx / maxᵢ(|uᵢ| + aᵢ)
dUᵢ/dt = (Fᵢ₋½ − Fᵢ₊½) / Δx
```

После выбора фактического шага `evaluateForStep(state, dt, rates)` передаёт его [схеме](../include/numerics/methods/schemes/EulerFaceScheme.hpp). Она готовит по два примитивных состояния для каждой грани. Оператор вычисляет поток через [RiemannFlux](riemann.md#поток-на-грани) и использует его в соседних ячейках с противоположными знаками. На периодическом стыке первый и последний индексы обозначают одну физическую грань.

В C++ для точного потока можно вызвать `FiniteVolume(mesh)`. Для Роу подключите `numerics/methods/riemann/RoeRiemannSolver.hpp` и передайте поток явно.

```cpp
FiniteVolume op(mesh, std::make_unique<RoeRiemannSolver>(1.4), 0.4);
```

## Шаг по времени

| Тип | Контракт |
| --- | --- |
| [`TimeIntegrator<Dim>`](../include/numerics/integrators/TimeIntegrator.hpp) | Принимает состояние, оператор и допустимый `dt`. Возвращает новые поля. |
| [`ExplicitEuler<Dim>`](../include/numerics/integrators/ExplicitEuler.hpp) | Вызывает `evaluateForStep()` и считает `U_new = U_old + dt · rates` для каждой компоненты. |
| [`Solver<Dim>`, `RunOptions`](../include/numerics/solvers/Solver.hpp) | Интерфейс `state()`, `maxTimeStep()`, `step(dt)`, `run(endTime, observer, options)`. Опции задают частоту вызова наблюдателя, предел числа шагов и режим постоянного шага. |
| [`ExplicitSolver<Dim>`](../include/numerics/solvers/ExplicitSolver.hpp) | Хранит текущее состояние и владеет оператором и интегратором. Выбирает минимум ограничений по шагу, укорачивает последний шаг до `endTime` и принимает новый слой после проверки. |

Наблюдатель получает `const State<Dim>&` на старте, после каждого `saveEvery` шагов и на финише. Это место для записи результата или расчёта диагностик.

У `RunOptions` по умолчанию `saveEvery = 1`, `maxSteps = 1000000`, `fixedStep = false`.
При `fixedStep = true` решатель запоминает первый допустимый шаг и вычисляет очередной момент
от начала текущего `run` по номеру шага. Последний шаг может быть короче. Если допустимый
предел стал меньше запрошенного шага, решатель остановится с ошибкой. Для переноса
с постоянной скоростью предел по CFL остаётся неизменным.

## Линейный перенос

Пример выполняет [один шаг на пяти ячейках](transport-chain.md#первый-шаг-вручную)
без TOML. Сохраните блок в `build/transport-demo.cpp` после `make build`.

```cpp
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/methods/TransportUpwind.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"
#include <array>
#include <iostream>
#include <memory>
#include <utility>

int main() {
  CartesianMesh<1> mesh({0.0}, {0.2}, {5});
  State<1> initial(mesh, {"u"});
  const std::array<double, 5> u{2, -1, 3, 4, 0};
  for (std::size_t i = 0; i < u.size(); ++i)
    initial.component(0)[i] = u[i];

  auto op = std::make_unique<TransportUpwind1D>(
      mesh, TransportEquation1D(1.0), 0.5);
  ExplicitSolver<1> solver(std::move(initial), std::move(op),
                           std::make_unique<ExplicitEuler<1>>(), 1.0);
  solver.step(0.1);
  for (std::size_t i = 0; i < u.size(); ++i)
    std::cout << solver.state().component(0)[i] << ' ';
  std::cout << '\n';
}
```

Команды для одноконфигурационной сборки CMake на macOS или Linux из корня проекта

```sh
c++ -std=c++17 -I numerical-solver/include build/transport-demo.cpp build/libnumerics.a -o build/transport-demo
./build/transport-demo
```

Ожидаемый вывод — `1 0.5 1 3.5 2`. Последний аргумент конструктора решателя ограничивает
шаг сверху. Здесь срабатывает более строгая граница CFL·Δx/a = 0,1. Для остальных схем
создайте [`TransportOperator1D`](../include/numerics/methods/TransportOperator.hpp) с нужным
`TransportScheme` и при необходимости `TVDLimiter`. Вызов `evaluate` без `dt` поддерживает
только схема против потока. Интегратор использует `evaluateForStep` для всех восьми вариантов.

## Пример из C++

```cpp
#include "numerics/integrators/ExplicitEuler.hpp"
#include "numerics/methods/FiniteVolume.hpp"
#include "numerics/problems/RiemannProblem1D.hpp"
#include "numerics/solvers/ExplicitSolver.hpp"

int main() {
  CartesianMesh<1> mesh({0.0}, {0.01}, {100});
  auto initial = RiemannProblem1D({1, 0, 1}, {0.125, 0, 0.1}, 0.5).initialState(mesh);
  ExplicitSolver<1> solver(initial, std::make_unique<FiniteVolume>(mesh),
                          std::make_unique<ExplicitEuler<1>>(), 0.01);
  solver.run(0.25);
}
```

При сборке собственного CMake-таргета подключи `numerics` через `target_link_libraries()`. Наблюдатель можно передать прямо в `run()`. Чтобы писать CSV, внутри наблюдателя вызывай `writer.write(state)` для экземпляра `CsvResultWriter`. [Контракт записи](results.md#сеточный-вывод)

## Подвижная сетка

В «кресте» [CrossState](../include/numerics/models/CrossState.hpp) владеет узлами и ячейками.
Координаты входят в состояние. При перемещении узлов разность `nodes[i+1].x − nodes[i].x`
задаёт ширину ячейки i. Деление её постоянной массы на ширину даёт новую плотность.
[Схема размещения полей](cross-chain.md#где-хранятся-величины) показывает, как совмещены индексы.

### Пример вызова из C++

Пример воспроизводит [Сода](../../configs/zachet/cross/sod.toml) с q12.
Для сборки достаточно связать свою цель CMake с `numerics`.

```cpp
#include "numerics/diagnostics/CrossMetrics.hpp"
#include <iostream>

int main() {
  const CrossProblem1D problem{EulerEquations{1.4}, {1, 0, 1}, {0.125, 0, 0.1},
                               0, 1, 0.5, 200, CrossBoundary::Pressure};
  const CrossStepper stepper(problem, {CrossEnergy::Internal, 0.2, 0.3, 2.0});
  auto state = stepper.initialState();
  const double endTime = 0.2;
  while (state.time < endTime) {
    stepper.advance(state, endTime);
  }
  const auto balance = crossBalance(state, stepper);
  std::cout << state.time << " " << balance.mass << '\n';
}
```

Ожидаемый вывод — `0.2 0.5625`. В `advance` передаётся время окончания расчёта.
Сам метод выполняет один принятый шаг и возвращает `CrossStep`. Если нужны
сведения о работе границ или числе повторов, сохраняйте этот результат внутри цикла.
При невозможности продолжить расчёт метод выбрасывает исключение, оставляя
последнее принятое состояние доступным вызывающему коду.
