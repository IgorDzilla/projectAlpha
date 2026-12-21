# Численные решатели

[Выбор решателя](docs/README.md) · [Сборка](../README.md#сборка-и-тесты) · [Проверки](tests/README.md)

## Линейный перенос

`transport-cli` решает уравнение переноса на периодической сетке. В `State<1>`
хранится одно поле средних `u`. Постоянная положительная скорость задаётся в модели.
[Классические схемы и TVD](docs/transport.md) используют общий цикл `ExplicitSolver<1>`.

Из корня репозитория выполните

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target transport-cli
./build/transport-cli configs/zachet/linear/composite.toml --output-dir results/composite-demo
```

Выберите новый или пустой каталог. На 100 ячейках с Minmod программа выполнит
1000 шагов до t = 5. Проверьте в `run.txt` начальную и конечную массу около 0,45.
В `solution.csv` будут два слоя, в `history.csv` — 1001 строка данных с учётом старта.

[Параметры](docs/running.md#transport-cli) · [Шаг по коду](docs/transport-chain.md) · [Пример на C++](docs/grid.md#линейный-перенос) · [Файлы](docs/results.md#transport-cli) · [Серия](docs/transport.md#серия-и-проверка)

## Лагранжева газовая динамика

[`cross-cli`](docs/cross.md) решает задачу о распаде разрыва на подвижной сетке.
Координаты и скорости заданы в узлах, термодинамические величины — в ячейках.
[Цепочка вызовов](docs/cross-chain.md) показывает, как `CrossProblem1D` создаёт
`CrossState`, а `CrossStepper` обновляет скорости, координаты и энергию.
[Пример на C++](docs/grid.md#подвижная-сетка) вызывает численное ядро без TOML.

Из корня репозитория выполните

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target cross-cli
./build/cross-cli configs/zachet/cross/sod.toml --output-dir results/cross/sod
```

Начните с `summary.csv` и `profile.csv`. Повторный запуск в той же папке заменит файлы расчёта.
[Параметры](docs/running.md#cross-cli) · [Форматы CSV](docs/results.md#cross-cli) · [Вся серия](docs/cross.md#серия-34)

## Одномерное волновое уравнение

`wave-cli` решает `u_tt = c²u_xx` явной центральной схемой на равномерной
сетке. Сейчас поддерживаются заданные смещения на концах (`dirichlet`) и источники
`constant`/`function` для начальных и граничных значений. Шаг обязан
удовлетворять `c·dt/dx ≤ 1`. Скорость в CSV на первом слое равна заданной
начальной скорости, затем оценивается обратной разностью по времени.

Из каталога `project Alpha`:

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target wave-cli
./build/wave-cli configs/wave_1d.toml --output-dir results/wave-example
```

В `results/wave-example/solution.csv` находятся колонки `t,x,position,velocity`.
Первый и последний слои записываются всегда, промежуточные — через
`output.save_every` шагов. Каталог вывода должен быть новым или пустым.

Внутри расчёт проходит через `CartesianMesh<1>`, узловые `Field` в `State<1>`,
`WaveProblem1D`, `WaveEquation1D`, `CentralDifference1D`, `CentralWaveStepper`,
общий `ExplicitSolver<1>` и `WaveCsvResultWriter`. Третье поле состояния,
`previous_position`, хранит прошлый временной слой для центральной формулы;
в CSV оно не выводится.

## Задача Римана для идеального газа

В режиме TOML v3 `solver-cli` читает два постоянных состояния газа слева и справа от разрыва,
один раз решает задачу Римана и отбирает точный профиль в заданный момент времени.
Для сеточного режима v4 см. [выбор схемы и пример запуска](../README.md#сеточный-расчёт-сода).
Слово «точный» относится к автомодельному решению; давление звёздной области
находится численным поиском корня с заданным допуском.

## Быстрый запуск

Из корня репозитория:

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target solver-cli
./build/solver-cli configs/toro_1.toml --output-dir results/sod-1
```

Каталог результата должен быть новым или пустым. `solution.csv` содержит
начальные значения и точный профиль при `domain.t[1]` в `grid.points` точках.
`run.txt` содержит найденные `p_star`, `u_star`, типы и скорости волн. Для построения графиков в `results/sod-1/plots/` запустите
[постобработку](docs/running.md#графики) с NumPy и Matplotlib.

[Подробная инструкция](docs/running.md) · [Карта модулей](docs/README.md).
Для постобработки см. [форматы результатов](docs/results.md#python).

## Рабочий путь

```text
configs/toro_1.toml
  -> main.cpp -> EulerConfig.cpp -> EulerRun.cpp
  -> ExactEulerRiemannSolver::solve(left, right)       один раз
  -> ExactEulerRiemannSolver::sample(solution, x/t)   для точек профиля
  -> State<1> (CellCenter) -> CsvResultWriter          сохранение выборок
  -> solution.csv + run.txt -> plot_toro.py
```

`EulerEquations` переводит между примитивными и консервативными переменными.
Число `grid.points` определяет только плотность выборки профиля; оно не меняет
само решение Римана. `domain.t` задаёт начальный момент и момент просмотра:
время нужно для положения движущихся волн, но не для интегрирования по времени.

В сеточном режиме `solver-cli` использует `FiniteVolume`, `ExplicitEuler` и
`ExplicitSolver` для обновления средних по ячейкам. Волновой TOML v1 читает
`utils/ConfigProcessor` для отдельного `wave-cli`.

Пять точных задач Торо и свойства волн проверяет `riemann-test`:

```sh
cmake -S numerical-solver -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

[Проверки и графики по всем пяти задачам](tests/README.md).
