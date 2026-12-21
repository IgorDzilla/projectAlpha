# Карта модулей

[Главная](../../README.md) · [Запуск](running.md) · [Тесты](../tests/README.md)

## Выбор решателя

| Расчёт | Где хранится состояние | Как получить результат |
|---|---|---|
| Каверна 2D | Плотность и два импульса в узлах | [`cavity-cli`](cavity.md) |
| Линейный перенос | Одно поле средних `u` на периодической сетке | [`transport-cli`](running.md#transport-cli) · [Серия](transport.md#серия-и-проверка) |
| Точный профиль газа | Два состояния и решение задачи Римана | [`solver-cli`, v3](running.md#собрать-и-запустить) |
| Конечные объёмы | Средние в ячейках неподвижной сетки | [`solver-cli`, v4](../../README.md#сеточный-расчёт-сода) |
| Лагранжев «крест» | Движущиеся узлы и ячейки постоянной массы | [`cross-cli`](running.md#cross-cli) |
| Волновое уравнение | Узловые поля на неподвижной сетке | [`wave-cli`](../README.md#одномерное-волновое-уравнение) |

```mermaid
flowchart TD
    CA["cavity-cli"] --> CS["CavityStepper"] --> CF["State&lt;2&gt; в узлах"]
    A["solver-cli · v3"] --> B["EulerRun"] --> R["ExactEulerRiemannSolver"]
    C["solver-cli · v4"] --> D["FiniteVolumeRun"] --> E["ExplicitSolver"]
    E --> F["ExplicitEuler и FiniteVolume"] --> Face["RiemannFlux"]
    Face -->|exact| G["GodunovFlux"] --> R
    Face -->|roe, roe_nofix| Roe["RoeRiemannSolver"] --> M
    H["cross-cli"] --> I["CrossRun"] --> J["CrossProblem1D и CrossState"]
    J --> K["CrossStepper"] --> L["CrossMetrics"]
    I -->|эталон после цикла| R
    R --> M["EulerEquations"]
    K --> M
    P["transport-cli"] --> Q["runTransport"] --> E
    Q --> U["TransportProblem1D и TransportEquation1D"]
    E --> S["ExplicitEuler и TransportOperator1D"]
    E -->|наблюдатель переноса| Y["transport::History"]
    W["wave-cli"] --> V["WaveRun"] --> E
    E --> T["CentralWaveStepper и CentralDifference1D"]
```

В методе Годунова решение задачи Римана даёт поток на грани. В «кресте» узлы
ускоряются под действием разности давлений. Точное решение нужно для оценки ошибки
после расчёта. Подробные разборы с переходами к строкам исходников доступны для
[переноса](transport-chain.md), [ГК](godunov-kolgan-chain.md), [ГКР](godunov-kolgan-rodionov-chain.md) и [«креста»](cross-chain.md).

## Модули

| Модуль | За что отвечает | Где читать |
| --- | --- | --- |
| `apps/transport-cli/` | Чтение TOML, настройка решателя, вывод профилей и истории | [Запуск](running.md#transport-cli) · [Результаты](results.md#transport-cli) |
| `TransportEquation1D`, `TransportProblem1D` | Скорость и физический поток, начальные и точные средние | [Постановка](transport.md) |
| `TransportOperator1D`, `TransportFlux.hpp`, `TVDLimiter.hpp` | Периодические соседи, приращения и ограниченные потоки | [Один шаг](transport-chain.md) |
| `TransportMetrics.hpp` | Ошибки, масса и история полной вариации | [Диагностика](results.md#transport-cli) |
| `zachet_table.py`, `transport_series.py`, `process_results.py`, `plot_transport.py` | Запуск серий, проверка, общая таблица и графики | [Общий запуск](../../README.md#общий-запуск-зачётных-серий) |
| `apps/cross-cli/` | Чтение TOML, цикл по времени, сравнение с эталоном и запись пяти CSV | [Раздел 3](cross.md) |
| `CrossProblem1D`, `CrossState`, `CrossStepper`, `CrossMetrics` | Начальная сетка, узлы и ячейки, один шаг и баланс | [Устройство «креста»](cross-chain.md) |
| `scripts/run_cross.py` | Подбор CFL, 8 основных и 16 контрольных расчётов, таблицы и рисунки | [Серия 3.4](cross.md#серия-34) |
| `apps/solver-cli/` | Аргументы, газовый TOML v3/v4, точный профиль или сеточный расчёт, запись результатов | [Запуск](running.md) |
| `configs/` | Входы для переноса, газа, «креста» и волновой задачи | [Входные параметры](running.md) |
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
| `transport-cli` | Исполняемый файл из `apps/transport-cli/`. Использует `numerics` и заголовок `utils/toml.hpp`. |
| `cross-cli` | Исполняемый файл из `apps/cross-cli/`. Использует `numerics` и заголовок `utils/toml.hpp`. |
| `wave-cli` | Волновое приложение, связанное с `numerics` и `config-reader`. |
| `config-reader` | Статическая библиотека для волнового TOML. Собирает `toml-processor.cpp` и `math-expression.cpp`. |
| `toro-plots` | Запуск `riemann-test` с последующей обработкой в Python. Цель появляется при `BUILD_TESTING=ON` и наличии интерпретатора. |

Синтаксис TOML разбирает включённый в репозиторий `utils/toml.hpp`. Каждое приложение проверяет собственный набор секций и ключей.

## Заготовки

В этих заголовках предусмотрены места для дальнейшего расширения библиотеки.

| Каталог | Файлы |
| --- | --- |
| `models/` | `HeatEquation.hpp` |
| `integrators/` | `RungeKutta4.hpp` |
| `solvers/` | `LinearSolver.hpp` |
| `parallel/` | `ExecutionMode.hpp`, `ParallelFor.hpp` |

Планы для HLL, MPI, OpenMP и форматов вывода описаны в [архитектурном проекте](architecture.md).
