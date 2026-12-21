# Project Alpha

Одномерная газодинамика и волновое уравнение на C++17.

| Задача | Программа | Пример входа |
|---|---|---|
| Точный распад разрыва | [`solver-cli`, v3](#точный-профиль-сода) | [Сод](configs/toro_1.toml) |
| Годунов, ГК и ГКР на неподвижной сетке | [`solver-cli`, v4](#сеточный-расчёт-сода) | [Сод](configs/sod_fv.toml) |
| «Крест» на подвижной сетке | [`cross-cli`](#лагранжева-схема-крест) | [Сод](configs/zachet/cross/sod.toml) · [Торо‑3](configs/zachet/cross/toro3.toml) |
| Волна с заданными смещениями на концах | [`wave-cli`](numerical-solver/README.md#одномерное-волновое-уравнение) | [Стоячая волна](configs/wave_1d.toml) |

## Лагранжева схема «крест»

Узлы движутся вместе с газом. Расстояние между ними меняется, масса каждой ячейки остаётся постоянной. В [разделе 3 зачёта](numerical-solver/docs/cross.md) сравниваются четыре варианта вязкости и три формы уравнения энергии.

[Устройство и первый шаг вручную](numerical-solver/docs/cross-chain.md) · [Настройки TOML](numerical-solver/docs/running.md#cross-cli) · [Расшифровка CSV](numerical-solver/docs/results.md#cross-cli)

```sh
cmake -S numerical-solver -B build-zachet-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-zachet-release --target cross-cli
./build-zachet-release/cross-cli configs/zachet/cross/sod.toml --output-dir results/cross/sod
python3 scripts/run_cross.py
```

Последняя команда запускает всю серию и строит графики в `results/cross/`. Для неё нужны Python 3.11+, NumPy и Matplotlib. В `table.csv` попадают только восемь основных расчётов, в `energy_balance.csv` — все 24.

## Сеточный расчёт Сода

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target solver-cli
./build/solver-cli configs/sod_fv.toml --output-dir results/sod-fv
```

В [примере TOML v4](configs/sod_fv.toml) заданы 200 ячеек, CFL = 0,45 и конечное время 0,25. Схема задаётся в `[solver]` полем `scheme` при `method = "finite_volume"`.

| `scheme` | Состояния для потока Годунова |
| --- | --- |
| `godunov` | Средние соседних ячеек на текущем слое |
| `godunov_kolgan` | Реконструкция примитивных переменных с minmod на текущем слое |
| `godunov_kolgan_rodionov` | Реконструкция с minmod и предиктор Родионова на полушаге |

Для сравнения поменяйте `scheme` и запустите команду с новым каталогом вывода. В `solution.csv` записываются начальный и конечный слои по физическим ячейкам. В `run.txt` — схема, ограничитель, CFL, число замен при нарушении положительности, статус и последнее принятое время. Без секции `[output]` и параметра `--output-dir` расчёт выполняется в памяти.

Пара `boundaries.left.type` и `boundaries.right.type` принимает `transmissive` для свободного выхода или `periodic` для периодической задачи. Шаг равен `CFL · Δx / maxᵢ(|uᵢ| + aᵢ)` и укорачивается до конечного времени. Положительные CFL выше единицы доступны для экспериментов на устойчивость.

### Ошибка плотности и лишняя полная вариация

Для тестов Торо CLI выводит метрики конечного слоя в консоль и в `run.txt`. Эталон — точное решение исходной задачи Римана при том же прошедшем времени. Каждая ячейка делится по положениям ударов, контакта и краёв вееров. На каждом отрезке применяется квадратура Гаусса–Лежандра по 16 точкам. При нулевой длительности среднее вычисляется аналитически по долям начальной ступеньки.

| Поле | Определение |
| --- | --- |
| `epsilon_n` | Среднее по N ячейкам абсолютного отклонения численной плотности от точной средней плотности ячейки |
| `tv_numerical`, `tv_exact` | Суммы модулей разностей соседних физических ячеек для численной и эталонной плотности |
| `tv_plus` | `tv_numerical − tv_exact`. Отрицательная величина допустима при сглаживании экстремума. |

Если скачок пересекает ячейку, значение плотности в её центре может отличаться от среднего на величину порядка самого скачка. Даже для идеальных численных средних такая подмена вносит в норму вклад порядка `1/N`. Доля ячейки слева от скачка меняется при сгущении сетки, поэтому и наблюдаемый порядок по последовательным ошибкам может колебаться. При периодическом распаде на стыке области возникает вторая задача Римана. Для положительного времени CLI помечает такой эталон как недоступный.

### Сравнение схем на тестах Торо

Сравнительные серии запускаются из корня проекта после сборки `solver-cli`.

```sh
python3 plot_toro_comparison.py all --output results/toro-study
```

Вместо `all` можно выбрать `part2` (сравнение профилей), `part3` (перебор CFL), `part4` (сходимость на разрывах), `part4.2` (сходимость на гладкой волне) или `part6` (диагностика численного перегрева в Торо‑2). Скрипт пишет в новый каталог. Для запуска нужны Python 3.11+, NumPy и Matplotlib. [Методика и результаты для Торо](numerical-solver/docs/toro-experiments.md)

### Сходимость на энтропийной волне

Один сеточный расчёт запускается командой `./build/solver-cli configs/entropy_wave.toml`. В конфиге используются периодические границы, `u = p = 1` и синусоидальная плотность. Команда запуска всей серии из 63 расчётов:

```sh
python3 plot_toro_comparison.py part4.2 --output results/entropy-wave
```

Серия сохраняет `convergence.csv`, `convergence.png` и `local-error.png`. [Постановка, оценка порядка и результаты](numerical-solver/docs/entropy-wave.md)

## Точный профиль Сода

Из корня репозитория:

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target solver-cli
./build/solver-cli configs/toro_1.toml --output-dir results/sod-1
```

Для задачи Сода программа выведет `p* ≈ 0.30313` и `u* ≈ 0.92745`. В `results/sod-1` появятся `solution.csv` с профилями и `run.txt` с параметрами запуска. Для повтора укажи новый или пустой каталог. Достаточно CMake 3.16+ и компилятора C++17. NumPy и Matplotlib нужны только для графиков.

Для MinGW/GCC CMake включает большие объектные файлы при сборке ExprTk.
В 32-битной сборке газового решателя также включаются вычисления через SSE2,
чтобы повторные проверки шага использовали одинаковую точность `double`.

## Пункт 5: замеры стоимости расчёта

Сборка Release, запуск тестов и замеров из корня проекта:

```sh
cmake -S numerical-solver -B build-benchmark -DCMAKE_BUILD_TYPE=Release
cmake --build build-benchmark --parallel 2
ctest --test-dir build-benchmark --output-on-failure
python benchmark_part5.py --build build-benchmark --output results/part5
```

Скрипт измеряет время интегрирования на тесте Сода и гладкой энтропийной волне.
Перед повторными замерами выполняется один прогревочный расчёт. Число повторов
задаётся `--repeats`, размеры сеток — `--sizes 100 200 400 800`.
CFL можно менять отдельно: `--cfl-godunov`, `--cfl-gk`, `--cfl-gkr`.
Нужны Python 3.11+, NumPy и Matplotlib. Каталог результатов должен быть новым.

CLI выводит `integration_seconds`, `accepted_steps`, `riemann_solves` и
`physical_flux_evaluations`. Реальные счётчики вызовов сравниваются с ожидаемыми
значениями. Начальная и конечная запись профилей и расчёт эталонной ошибки
не входят в измеренное время интегрирования.

## Пункт 6: контрольные расчёты и реконструкции

```sh
python study_part6.py --build build-benchmark --output results/part6
python study_reconstruction.py --build build-benchmark --test 2 --output results/reconstruction-toro2
python study_reconstruction.py --build build-benchmark --test 3 --output results/reconstruction-toro3
python study_reconstruction.py --build build-benchmark --test 5 --output results/reconstruction-toro5
```

Параметр `--cfl 0.2` у `study_reconstruction.py` меняет CFL, а `--sizes 200 800`
задаёт сетки. Повторная обработка сохранённых данных без запуска новых расчётов:
`python study_reconstruction.py --stage analyze --output results/reconstruction-toro2`.
Подробный список параметров каждого скрипта выводится с `--help`.

Для ГК и ГКР параметр CLI `--reconstruction` выбирает `primitive` (по умолчанию),
`conservative` или `characteristic`. Minmod применяется соответственно к
примитивным переменным, консервативным переменным или локальным характеристическим
амплитудам. Исходный временной предиктор ГКР сохраняется. Параметр
`--slope-scale` задаёт множитель наклонов от 0 до 1. По умолчанию он равен 1.

Если хотя бы на одном краю ячейки реконструкция даёт неположительную плотность
или давление, схема обнуляет наклон этой ячейки и возвращает состояние центра
на обоих краях. Так сохраняется симметрия приращений относительно центра.
Счётчик `replacements` учитывает каждый недопустимый край. В ГКР проверка
выполняется перед предиктором и при реконструкции на полушаге.
Допустимость средних после шага решатель проверяет отдельно.

Флаг CLI `--history` требует каталога вывода и сохраняет диагностику каждого шага
в `history.csv`, а также промежуточные профили. При включённой истории её вычисление
и запись входят в `integration_seconds`; скрипты измеряют время отдельно без неё.
Прерванные расчёты сохраняют последнее принятое состояние и статус `failed`.
Все создаваемые результаты остаются в заданном каталоге `results/`.

## Где искать

| Что нужно | Документ |
| --- | --- |
| Понять, через какие модули проходит расчёт | [Карта модулей](numerical-solver/docs/README.md) |
| Проследить один шаг «креста» по коду | [Цепочка вызовов](numerical-solver/docs/cross-chain.md) · [Формулы и эксперименты](numerical-solver/docs/cross.md) |
| Запустить CLI или составить TOML | [Запуск и формат входа](numerical-solver/docs/running.md) |
| Вызвать точный решатель из C++ | [Газовая модель и задача Римана](numerical-solver/docs/riemann.md) |
| Собрать сеточный расчёт из библиотеки | [Сетка, потоки и интегрирование](numerical-solver/docs/grid.md) |
| Прочитать результаты, запустить Торо и построить графики | [Файлы расчёта и постобработка](numerical-solver/docs/results.md) · [Тесты](numerical-solver/tests/README.md) |
| Подключить парсер волновых конфигов | [utils](utils/README.md) |
| Посмотреть проект расширения комплекса | [Архитектура и развитие](numerical-solver/docs/architecture.md) |
