# Запуск решателей

[Карта модулей](README.md) · [Результаты](results.md) · [Тесты](../tests/README.md)

| Задача | Инструкция |
|---|---|
| Линейный перенос | [transport-cli и его TOML](#transport-cli) · [Серия из 56 расчётов](transport.md#серия-и-проверка) |
| Лагранжева схема «крест» | [cross-cli и его TOML](#cross-cli) |
| Точный распад разрыва | [solver-cli v3](#собрать-и-запустить) · [Параметры](#параметры-toml) |
| Метод конечных объёмов | [solver-cli v4](../../README.md#сеточный-расчёт-сода) |
| Волновое уравнение | [wave-cli](../README.md#одномерное-волновое-уравнение) |

Все команды выполняются из корня репозитория.

## transport-cli

[Синусоида](../../configs/zachet/linear/sine.toml) · [Ступенька и гладкий импульс](../../configs/zachet/linear/composite.toml) · [Чтение параметров](../apps/transport-cli/config/TransportConfig.cpp#L47) · [Выходные файлы](results.md#transport-cli)

Соберите приложение и проверьте первый пример без записи файлов.

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target transport-cli
./build/transport-cli configs/zachet/linear/sine.toml
```

В сводке должны быть `status=complete`, `scheme=upwind`, `final_time=1` и `accepted_steps=40`.
Для сравнения двух ограничителей оставьте исходный пример без изменений. В копии замените
только `limiter = "minmod"` на `limiter = "mc"`. Следующие команды создают отдельные
каталоги для обоих вариантов в уникальной временной папке.

```sh
demo=$(mktemp -d)
sed 's/limiter = "minmod"/limiter = "mc"/' configs/zachet/linear/composite.toml > "$demo/mc.toml"
./build/transport-cli configs/zachet/linear/composite.toml --output-dir "$demo/minmod"
./build/transport-cli "$demo/mc.toml" --output-dir "$demo/mc"
grep -E '^(scheme|accepted_steps|L1|TV_growth)=' "$demo/minmod/run.txt" "$demo/mc/run.txt"
```

Оба расчёта займут 1000 шагов. В `scheme` появятся `tvd_minmod` и `tvd_mc`.
В этом примере `L1` по полному профилю составляет около 0,109857 у Minmod
и 0,044647 у MC. Отдельные запуски не обновляют общую таблицу.

### Параметры переноса

| Ключ | Допустимое значение |
|---|---|
| `config_version` | Целое число `1`. Версия относится к формату `transport-cli`. |
| `problem.type` | `"linear_transport_1d"` |
| `parameters.speed` | Конечная положительная скорость a |
| `domain.x`, `domain.t` | Отрезок `[0, 1]` и пара `[t_start, t_end]` с t_end ≥ t_start. Время сдвига профиля отсчитывается от t_start. |
| `grid.cells` | Целое N ≥ 2 для `upwind`, N ≥ 3 для остальных схем |
| `initials.type` | `"sine"` или `"composite"`. Формулы приведены в [описании серии](transport.md#серия-и-проверка). |
| `boundaries.type` | `"periodic"` |
| `solver.scheme` | `"upwind"`, `"lax_friedrichs"`, `"lax_wendroff"`, `"beam_warming"` или `"tvd"` |
| `solver.limiter` | Обязателен только для `"tvd"`. Допустимы `"minmod"`, `"vanleer"`, `"superbee"`, `"mc"`. Для классической схемы ключ следует удалить. |
| `solver.cfl` | Число из (0, 1]. В зачётной серии используется 0,5. |
| `output.directory` | Необязательная секция `[output]`. Если она указана, требуется непустая строка `directory` с путём относительно папки TOML или абсолютным путём. |

Кроме `output.directory` и зависящего от схемы `solver.limiter`, все поля таблицы обязательны. Неизвестные ключи отклоняются.
Параметр `--output-dir` имеет приоритет и отсчитывается от рабочего каталога.
Для записи выберите новый или пустой каталог. Сводка печатается в терминале даже без записи.

Если появляется `Expected a known TVD limiter`, проверьте, что в TOML указаны
`scheme = "tvd"` и отдельный `limiter`. Имя вида `tvd_mc` используется в результатах.
Синтаксис волнового TOML v1 описан [отдельно](../../utils/toml_config_spec.md).

## cross-cli

```sh
cmake -S numerical-solver -B build-zachet-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-zachet-release --target cross-cli
./build-zachet-release/cross-cli configs/zachet/cross/sod.toml --output-dir results/cross/sod
./build-zachet-release/cross-cli configs/zachet/cross/toro3.toml --output-dir results/cross/toro3
```

[Сод](../../configs/zachet/cross/sod.toml) и [Торо‑3](../../configs/zachet/cross/toro3.toml)
используют N = 200, γ = 1,4, границы [0, 1] и разрыв в x = 0,5.
Для Сода в разделе 3 конечное время равно 0,2. В примере для `solver-cli` оно равно 0,25.

**Формат входа.** Все перечисленные поля обязательны. [Парсер](../apps/cross-cli/CrossConfig.cpp#L48)
отклоняет неизвестные ключи, в том числе `config_version` и `solver.method`.
Числа в TOML пишутся с десятичной точкой.

| Секция | Поля | Что проверяется |
|---|---|---|
| `[problem]` | `gamma`, `t_end`, `boundary` | γ > 1, конечное время > 0, старт в t = 0. `"pressure"` задаёт снаружи начальные давления, `"wall"` фиксирует крайние узлы. |
| `[grid]` | `x_min`, `x_max`, `cells` | Правая граница правее левой, число ячеек целое, не меньше двух. |
| `[initials]` | `discontinuity` | Разрыв совпадает с внутренним узлом. Для середины отрезка нужно чётное N. |
| `[initials.left]`, `[initials.right]` | `density`, `velocity`, `pressure` | Плотность и давление положительны, скорость конечна. |
| `[solver]` | `cfl`, `nu1`, `nu2` | 0 < CFL ≤ 1. Коэффициенты линейной и квадратичной вязкости неотрицательны. |
| `[solver]` | `energy_form` | `"internal"`, `"total"` или `"weighted"`. [Сравнение форм](cross.md#три-уравнения-энергии) |
| `[output]` | `directory` | Непустой путь относительно папки TOML. Аргумент `--output-dir` имеет приоритет и отсчитывается от места запуска. |

**Сравнение режимов.** Чтобы воспроизвести Сода без вязкости, в копии
`sod.toml` замените всю секцию `[solver]` следующим блоком.

```toml
[solver]
energy_form = "internal"
cfl = 0.2
nu1 = 0.0
nu2 = 0.0
```

Для q1 задайте только `nu1 = 0.3`, для q2 только `nu2 = 2.0`, для q12 оба коэффициента.
Оставьте второй коэффициент равным нулю, если соответствующее слагаемое выключено.
Метки q0, q1, q2, q12 использует скрипт серии.

**Повторный запуск в той же папке заменяет пять CSV.** Выбирайте отдельные
каталоги для разных вариантов. Код возврата 0 означает успех, 2 — неверную форму
команды, 1 — ошибку входа, расчёта или записи. При срыве интегрирования смотрите
`reason` и достигнутое время `t` в [summary.csv](results.md#cross-cli).

Для [полной серии](cross.md#серия-34) выполните `python3 scripts/run_cross.py`.
Скрипт использует оба штатных TOML, сам задаёт форму энергии, коэффициенты и CFL
и сохраняет фактический вход рядом с результатами каждого расчёта.

## Точное решение задачи Римана

Ниже приведены команды для `solver-cli` с TOML v3.

### Собрать и запустить

Нужны CMake и компилятор C++17:

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target solver-cli
./build/solver-cli configs/toro_1.toml --output-dir results/sod-1
```

`--output-dir` задаёт новый или пустой каталог результата. Без него каталог
берётся из `[output].directory` в TOML относительно папки самого TOML.
Изменение TOML не требует пересборки.

Программа решает исходный разрыв **один раз**. При `domain.t = [t0, tout]`
она сохраняет начальный профиль при `t0` и точный профиль при `tout`.
Для второй выборки используется автомодельная координата
`(x - initials.discontinuity) / (tout - t0)`. Если `tout == t0`,
сохраняется только начальный профиль.

### Результат

В CSV точки лежат в центрах равных интервалов: `x_i = x_min + (i + 0.5) · (x_max − x_min) / points`. При `x == x0` в начальном профиле берётся правое состояние.

- `solution.csv`: строки `time,point,x` и выбранные поля газа. `point` — номер
  точки отбора, а значения относятся к координате `x`, не являются средними
  по ячейкам. Время здесь обозначает момент просмотра решения, а не шаг схемы.
- `run.txt`: параметры задачи, `p_star`, `u_star`, плотности звёздных состояний,
  типы и скорости волн, число итераций поиска давления и `status=complete`.

При ошибке программа возвращает ненулевой код. Вакуумное решение пока не
поддерживается. Уже заполненный каталог результата не перезаписывается.

### Интерфейс приложения

| Вход | Что возвращается |
| --- | --- |
| [`readEulerConfig(path)`](../apps/solver-cli/config/EulerConfig.hpp) | `EulerConfig` с двумя состояниями, физическими параметрами, областью и опциями записи. Относительные пути внутри TOML разрешаются от папки файла. |
| `parseEulerConfig(table, baseDirectory)` | Та же структура из уже разобранного TOML. Базовую папку передаёт вызывающая сторона. |
| [`runEuler(config)`](../apps/solver-cli/EulerRun.hpp) | `EulerRunResult` с конечным временем, числом записанных профилей, `pStar` и `uStar`. Если в конфиге есть вывод, одновременно создаются файлы. |

Газовое приложение собрано в библиотеку `euler-app`. [Точка входа CLI](../apps/solver-cli/main.cpp) вызывает эти функции и возвращает `0` при успехе, `2` при ошибке аргументов, `1` при исключении чтения, расчёта или записи.

### Графики

Нужны Python, NumPy и Matplotlib:

```sh
python3 plot_toro.py results/sod-1
```

В `results/sod-1/plots/` появятся профиль, диаграмма состояний на плоскости
`p–u`, PDF и короткий отчёт. Линии на профиле показывают найденные положения
ударных волн, границ вееров разрежения и контакта.

### Параметры TOML

Формат этих конфигов имеет `config_version = 3`.

| Поле | Значение |
| --- | --- |
| `config_version` | Целое число `3` |
| `problem.type` | Только `euler_1d` |
| `parameters.gamma` | Показатель адиабаты идеального газа, больше 1 |
| `domain.x` | Интервал координат для отображения профиля |
| `domain.t` | Начальный момент и момент просмотра, `tout >= t0` |
| `grid.points` | Число точек отбора профиля, положительное целое |
| `initials.type` | Только `riemann` |
| `initials.discontinuity` | Координата исходного разрыва внутри `domain.x` |
| `initials.left`, `initials.right` | Плотность, скорость и давление с каждой стороны |
| `solver.method` | Только `exact_riemann` |
| `solver.exact` | Допуски и предел итераций поиска звёздного давления |
| `output.format` | Только `csv` |
| `output.directory` | Каталог результата |
| `output.fields` | Поля CSV: `density`, `momentum`, `energy`, `velocity`, `pressure` |

Секции `solver.exact` и `output` необязательны. Без `solver.exact` допуск равен `1e-6`, предел — 100 итераций. Без `output` и аргумента `--output-dir` результат выводится только в терминал. Ключи вне таблицы параметров отклоняются.

Плотность и давление должны быть положительными. `grid.points` задаёт только
выборку для файла и графика; изменение этого числа не меняет найденные волны.
Настроек CFL, граничных условий, потоков между ячейками и шага по времени в
этом формате нет.

### Все пять конфигов Торо

Для каждого запуска нужен отдельный каталог:

```sh
for i in 1 2 3 4 5; do
  ./build/solver-cli "configs/toro_${i}.toml" --output-dir "results/toro-run-1/toro_${i}" || break
done
python3 plot_toro.py results/toro-run-1
```

Для повторного запуска замени `toro-run-1` на другое имя. Отдельная цель
`toro-plots` дополнительно сверяет параметры волн с табличными эталонами Торо
и строит расширенный отчёт:

```sh
cmake -S numerical-solver -B build -DBUILD_TESTING=ON
cmake --build build --target toro-plots
```
