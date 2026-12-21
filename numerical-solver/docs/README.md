# Карта модулей

[Главная](../../README.md) · [Запуск](running.md) · [Тесты](../tests/README.md)

В проекте есть два способа получить решение. Для точного профиля `solver-cli` один раз находит распад разрыва и затем запрашивает значения на нужных лучах. В сеточном режиме CLI (TOML v4) `ExplicitSolver` обновляет средние по ячейкам шаг за шагом. Оба пути используют модель Эйлера и точный локальный решатель.

```mermaid
flowchart LR
    TOML["Газовый TOML v3"] --> CLI["solver-cli / EulerRun"]
    CLI --> Exact["ExactEulerRiemannSolver"]
    Exact --> Gas["EulerEquations"]
    CLI --> CSV["solution.csv, run.txt"]

    V4["Газовый TOML v4"] --> GridRun["solver-cli / FiniteVolumeRun"]
    GridRun --> Init["RiemannProblem1D"] --> State["Mesh, Field, State"]
    State --> Solver["ExplicitSolver"]
    Solver --> Euler["ExplicitEuler"]
    Euler --> FV["FiniteVolume"]
    FV --> Scheme["Годунов / ГК / ГКР"]
    FV --> Flux["GodunovFlux"]
    Flux --> Exact
    Solver --> Writer["CsvResultWriter"]
```

Пошаговые цепочки с переходами к строкам исходников: [Годунов — Колган](godunov-kolgan-chain.md) · [Годунов — Колган — Родионов](godunov-kolgan-rodionov-chain.md).

| Модуль | За что отвечает | Где читать |
| --- | --- | --- |
| `apps/solver-cli/` | Аргументы, газовый TOML v3/v4, точный профиль или сеточный расчёт, запись результатов | [Запуск](running.md) |
| `configs/` | Пять входных постановок Торо для CLI и тестов | [Входные параметры](running.md#параметры-toml) |
| `core/` | Геометрия сетки, место хранения величин, поля и время | [Сетка и состояние](grid.md#сетка-и-состояние) |
| `models/` | Примитивные и консервативные величины, уравнение состояния, физический поток и раскладка полей Эйлера | [Газовая модель](riemann.md#состояние-газа) |
| `problems/` | Начальные средние по ячейкам для задачи Римана | [Начальные данные](grid.md#начальные-данные) |
| `methods/riemann/`, `methods/fluxes/` | Локальное решение распада и поток через неподвижную грань | [Точный решатель и поток](riemann.md) |
| `methods/` | Контракт пространственного оператора и одномерные конечные объёмы | [Пространственный оператор](grid.md#пространственный-оператор) |
| `integrators/`, `solvers/` | Один явный шаг и цикл по времени с наблюдателем | [Шаг по времени](grid.md#шаг-по-времени) |
| `io/` | Запись сеточных слоёв | [Форматы результатов](results.md) |
| `utils/` | Независимый парсер волновых конфигов v1 и вычисление формул | [Документация utils](../../utils/README.md) |
| `tests/`, `plot_toro.py` | Проверки, выгрузка данных Торо, таблицы и рисунки | [Тесты](../tests/README.md) · [Постобработка](results.md) |
| `parallel/` | Места под будущие режимы исполнения | [Заготовки](#заготовки) |
| `plot_toro_comparison.py` | Сеточные профили, перебор CFL, сходимость и диагностика численного перегрева | [Сравнение схем на тестах Торо](toro-experiments.md) |

## Цели CMake

| Цель | Что собирается |
| --- | --- |
| `numerics` | Статическая библиотека. Публичные заголовки подключаются как `numerics/…`. |
| `euler-app` | Статическая библиотека с `EulerConfig` и `runEuler()`. Линкуется с `numerics`. |
| `solver-cli` | Исполняемый файл. Внутри вызывает `euler-app`. |
| `config-reader` | Статическая библиотека для волнового TOML. Собирает `toml-processor.cpp` и `math-expression.cpp`. |
| `toro-plots` | Запуск `riemann-test` с последующей обработкой в Python. Цель появляется при `BUILD_TESTING=ON` и наличии интерпретатора. |

Синтаксис TOML разбирает включённый в репозиторий `utils/toml.hpp`. У газа и волновой задачи разные схемы и разные парсеры.

## Заготовки

Эти заголовки сейчас пусты. Они показывают места расширения в дереве исходников.

| Каталог | Файлы |
| --- | --- |
| `core/` | `BoundaryCondition.hpp` |
| `models/` | `Transport.hpp`, `HeatEquation.hpp`, `WaveEquation.hpp` |
| `methods/` | `CentralDifference.hpp`, `Upwind.hpp` |
| `integrators/` | `CentralWaveStepper.hpp`, `RungeKutta4.hpp` |
| `solvers/` | `LinearSolver.hpp` |
| `parallel/` | `ExecutionMode.hpp`, `ParallelFor.hpp` |

Планы для HLL, MPI, OpenMP и форматов вывода описаны в [архитектурном проекте](architecture.md).
