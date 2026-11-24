# Точное решение Римана в Mesh / Field

Это отдельный пример адаптации без изменений рабочего `solver-cli` и библиотеки.
[ExactRiemannFieldSampler.hpp](ExactRiemannFieldSampler.hpp) вызывает `solve()`
один раз в конструкторе. Метод `sample(mesh, time)` берёт координаты из
`Mesh<1>` и возвращает `State<1>` с тремя `Field<double, 1>`:
`density`, `velocity`, `pressure`.

```text
left, right, gamma ──> ExactEulerRiemannSolver::solve() ──> RiemannSolution
                                                          │
Mesh<1>::cellCenter()/nodePosition() ──> x ──> xi ──> sample(solution, xi)
                                                          │
                                             State<1> из трёх Field<double, 1>
```

По умолчанию используются центры ячеек (`FieldLocation::CellCenter`), при
`FieldLocation::Node` — узлы, включая границы области. При начальном времени
значения берутся непосредственно из `left` или `right`; в точке разрыва
выбирается `right`. Для более позднего времени
`xi = (x - discontinuity) / (time - initialTime)`.

`Mesh` здесь задаёт **только координаты отбора**. Цикла временных шагов и
потоков между ячейками нет. Числа в полях — значения в точках, поэтому
`FieldLocation::CellAverage` адаптер отклоняет. Простая смена тега на
`CellAverage` не выполнит интегрирование точного профиля по объёму ячейки.

## Запуск примера

Из каталога `project Alpha`:

```sh
c++ -std=c++17 -I numerical-solver/include \
  numerical-solver/examples/exact_riemann_fields_demo.cpp \
  numerical-solver/src/models/EulerEquations.cpp \
  numerical-solver/src/methods/riemann/ExactEulerRiemannSolver.cpp \
  -o /tmp/exact-riemann-fields-demo
/tmp/exact-riemann-fields-demo
```

Пример использует задачу Сода, проверяет 200 значений в центрах и 201 значение
в узлах, затем печатает `p*`, `u*` и три точки профиля при `t=0.25`.
Оригинальные файлы сборки не меняются.

## Запись точечных профилей

`CsvResultWriter` теперь поддерживает режим `PointSamples` для точечных
значений в центрах ячеек. Для записи он ожидает консервативные компоненты
`density`, `momentum`, `energy`, поэтому три примитивных поля этого примера
нужно сначала преобразовать через `EulerEquations::toConservative`.
Сетка должна жить дольше возвращённого `State`: каждый `Field` хранит
ссылку на неё.
