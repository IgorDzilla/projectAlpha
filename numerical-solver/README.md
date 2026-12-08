# Численные решатели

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
`run.txt` содержит найденные `p_star`, `u_star`, типы и скорости волн. Графики
записываются в `results/sod-1/plots/`. Для Python нужны NumPy и Matplotlib.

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

В исходном коде остаются `FiniteVolume`, `ExplicitEuler` и `ExplicitSolver` как
отдельные реализации и учебные проверки. `solver-cli` их не вызывает.
`utils/ConfigProcessor` читает другой, волновой формат TOML v1 и также не
участвует в этом запуске.

Пять точных задач Торо и свойства волн проверяет `riemann-test`:

```sh
cmake -S numerical-solver -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

[Проверки и графики по всем пяти задачам](tests/README.md).
