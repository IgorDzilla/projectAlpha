# Сетка, потоки и интегрирование

[Карта модулей](README.md) · [Газовая модель](riemann.md) · [Выходные файлы](results.md)

Сеточные классы нужны, когда состояние хранится в ячейках и его требуется продвигать по времени. Они доступны через библиотеку `numerics`. Газовый CLI использует другой путь: отбор точек точного решения.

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

[`SpatialOperator<Dim>`](../include/numerics/methods/SpatialOperator.hpp) задаёт три операции: `validate(state)`, `evaluate(state, rates)` и `maxExplicitEulerStep(state)`. Оператор заполняет буфер производных. Время и исходное состояние обновляет уровень выше.

[`FiniteVolume`](../include/numerics/methods/FiniteVolume.hpp) реализует этот контракт для равномерной декартовой сетки 1D. Он восстанавливает примитивные значения в каждой ячейке и вызывает [`GodunovFlux`](riemann.md#поток-на-грани) на каждой грани. Для обеих внешних граней берёт состояние ближайшей внутренней ячейки и подставляет его с двух сторон. Это пропускающие условия в данной реализации.

```text
dUᵢ/dt = (Fᵢ₋½ − Fᵢ₊½) / Δx
Δt_CFL = CFL · Δx / max_face(signalSpeed)
```

Допустимый `CFL` — в интервале `(0, 0.5]`. Оператор переиспользует рассчитанные потоки, пока совпадают время и все значения состояния. По граням одного объекта `FiniteVolume` нельзя параллельно вызывать вычисления через этот кэш без согласования доступа.

## Шаг по времени

| Тип | Контракт |
| --- | --- |
| [`TimeIntegrator<Dim>`](../include/numerics/integrators/TimeIntegrator.hpp) | Принимает состояние, оператор и допустимый `dt`. Возвращает новые поля. |
| [`ExplicitEuler<Dim>`](../include/numerics/integrators/ExplicitEuler.hpp) | Вызывает `evaluate()` и считает `U_new = U_old + dt · rates` для каждой компоненты. |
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
