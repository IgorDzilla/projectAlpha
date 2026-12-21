# Сетка, потоки и интегрирование

[Карта модулей](README.md) · [Газовая модель](riemann.md) · [Выходные файлы](results.md)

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

## Пространственный оператор

[`FiniteVolume`](../include/numerics/methods/FiniteVolume.hpp) рассчитывает шаг по примитивным переменным в физических ячейках. Для реконструкции оператор добавляет по одной фиктивной ячейке с каждого края и заполняет их по заданным граничным условиям.

```text
Δt_CFL = CFL · Δx / maxᵢ(|uᵢ| + aᵢ)
dUᵢ/dt = (Fᵢ₋½ − Fᵢ₊½) / Δx
```

После выбора фактического шага `evaluateForStep(state, dt, rates)` передаёт его [схеме](../include/numerics/methods/schemes/EulerFaceScheme.hpp). Она готовит по два примитивных состояния для каждой грани. Оператор вычисляет поток через [GodunovFlux](riemann.md#поток-на-грани) и использует его в соседних ячейках с противоположными знаками. На периодическом стыке первый и последний индексы обозначают одну физическую грань.

## Шаг по времени

| Тип | Контракт |
| --- | --- |
| [`TimeIntegrator<Dim>`](../include/numerics/integrators/TimeIntegrator.hpp) | Принимает состояние, оператор и допустимый `dt`. Возвращает новые поля. |
| [`ExplicitEuler<Dim>`](../include/numerics/integrators/ExplicitEuler.hpp) | Вызывает `evaluateForStep()` и считает `U_new = U_old + dt · rates` для каждой компоненты. |
| [`Solver<Dim>`, `RunOptions`](../include/numerics/solvers/Solver.hpp) | Интерфейс `state()`, `maxTimeStep()`, `step(dt)`, `run(endTime, observer, options)`. Опции задают частоту сохранения и предел по числу шагов. |
| [`ExplicitSolver<Dim>`](../include/numerics/solvers/ExplicitSolver.hpp) | Хранит текущее состояние и владеет оператором и интегратором. Выбирает минимум ограничений по шагу, укорачивает последний шаг до `endTime` и принимает новый слой после проверки. |

Наблюдатель получает `const State<Dim>&` на старте, после каждого `saveEvery` шагов и на финише. Это место для записи результата или расчёта диагностик.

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
