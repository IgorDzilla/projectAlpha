# Как запустить один солвер

Выполняйте команды из корня проекта, где лежат `Makefile` и папка `configs/`.
Если нужная программа уже есть в `build/` и исходники не менялись, переходите к шагу 2.

## 1. Соберите нужную программу

Понадобятся CMake 3.16+, компилятор C++17 и Make. Для одиночного расчёта Python не нужен.
Первая команда настраивает сборку, вторая собирает выбранный солвер и его зависимости.
Здесь для примера выбран `solver-cli`. Для другой задачи замените имя после `--target` на имя из таблицы.

```sh
cmake -S numerical-solver -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target solver-cli --parallel 4
```

| Задача | Цель сборки | Основные файлы результата |
|---|---|---|
| Линейный перенос | `transport-cli` | `solution.csv`, `history.csv`, `run.txt` |
| Газодинамика на неподвижной сетке или точное решение | `solver-cli` | `solution.csv`, `run.txt` |
| Лагранжева схема «крест» | `cross-cli` | `profile.csv`, `summary.csv`, `diagnostics.csv` |
| Волновое уравнение | `wave-cli` | `solution.csv` |
| Каверна с движущейся крышкой | `cavity-cli` | `solution.csv`, `history.csv`, `run.txt` |

Чтобы сразу собрать все программы без запуска расчётов, выполните `make build`.

## 2. Выполните одну команду для своей задачи

Первый аргумент указывает на файл параметров TOML. Путь после `--output-dir` отсчитывается от места запуска и имеет приоритет над каталогом из TOML. **Для каждого запуска выбирайте новую папку.** При повторе замените, например, `sod-fv` на `sod-fv-2`. Некоторые программы отклоняют непустой каталог, а `cross-cli` может заменить старые файлы.

### Точное решение задачи Сода

```sh
./build/solver-cli configs/toro_1.toml --output-dir results/single/sod-exact
```

### Задача Сода по схеме Годунова

```sh
./build/solver-cli configs/sod_fv.toml --output-dir results/single/sod-fv
```

Оба примера доходят до `t=0.25`. Точный профиль вычисляется в 200 точках, сеточный расчёт использует 200 ячеек. Чтобы посмотреть сводку и начало сеточного решения, выполните

```sh
cat results/single/sod-fv/run.txt
head results/single/sod-fv/solution.csv
```

### Торо-1 с потоком Рое

```sh
./build/solver-cli configs/roe_toro1.toml --output-dir results/single/roe
```

### Линейный перенос синусоиды

```sh
./build/transport-cli configs/zachet/linear/sine.toml --output-dir results/single/sine
```

В `run.txt` ожидаются `status=complete` и `accepted_steps=40`. Для составного профиля используйте [composite.toml](configs/zachet/linear/composite.toml).

### Схема «крест» для задачи Сода

```sh
./build/cross-cli configs/zachet/cross/sod.toml --output-dir results/single/cross-sod
```

### Стоячая волна

```sh
./build/wave-cli configs/wave_1d.toml --output-dir results/single/wave
```

### Каверна при Re = 100

```sh
./build/cavity-cli configs/cavity.toml --output-dir results/single/cavity
```

Значение `stop=steady` означает, что расчёт достиг критерия стационарности до заданного времени `t_end`.

## 3. Как сменить схему без пересборки

Например, для WENO5 создайте копию входного файла Сода с изменённым полем `scheme` и передайте её той же программе. Исходный [sod_fv.toml](configs/sod_fv.toml) сохранится без изменений.

```sh
mkdir -p results/single
sed 's/scheme = "godunov"/scheme = "weno5"/' configs/sod_fv.toml > results/single/weno5.toml
./build/solver-cli results/single/weno5.toml --output-dir results/single/weno5
```

Для других вариантов измените поля секции `[solver]` в копии соответствующего TOML.

| Программа | Что можно изменить |
|---|---|
| `solver-cli`, метод `finite_volume` | `scheme` принимает `godunov`, `gk`, `gkr`, `semenov`, `eno3`, `weno5`, `maccormack`. Для Мак-Кормака укажите `flux = "none"`. Для остальных доступны `exact`, `roe`, `roe_nofix`, `osher`, `hll`, `hllc`. |
| `transport-cli` | Для `scheme = "tvd"` задайте `limiter` из списка `minmod`, `vanleer`, `superbee`, `mc`. Для `upwind`, `lax_friedrichs`, `lax_wendroff`, `beam_warming` удалите поле `limiter`. |
| `cross-cli` | `energy_form` принимает `internal`, `total` или `weighted`. Коэффициенты искусственной вязкости задают `nu1` и `nu2`. |

Подробнее см. [параметры входных файлов](numerical-solver/docs/running.md), [описание результатов](numerical-solver/docs/results.md) и [настройки каверны](numerical-solver/docs/cavity.md).
