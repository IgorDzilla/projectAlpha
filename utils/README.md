# utils

Библиотека чтения волновых конфигов и вычисления заданных в них формул.

## Что здесь лежит

| Файл | Зачем нужен |
| --- | --- |
| `toml.hpp` | Читает сам синтаксис TOML |
| `toml-processor.hpp` и `toml-processor.cpp` | Проверяют поля волнового конфига версии 1 и собирают объект Config |
| `math-expression.cpp` | Подготавливает и вычисляет формулы |
| `exprtk.hpp` | Библиотека, которая считает эти формулы |
| `exprtk-LICENSE.txt` | Лицензия ExprTk |
| `test.toml` | Пример волнового конфига |
| `tests/toml-processor-test.cpp` | Проверки ридера и формул |

## Как прочитать конфиг в C++

```cpp
#include "toml-processor.hpp"

auto config = tomlprocessor::ConfigProcessor::parse_file("utils/test.toml");
```

Путь к самому TOML задаётся относительно места запуска программы. Пути внутри TOML ридер считает относительно папки этого TOML.

При подключении через CMake используй цель `config-reader`. Она собирает оба файла: `toml-processor.cpp` и `math-expression.cpp`.

## Что возвращает парсер

`Config` содержит физические параметры, интервалы, шаги `dx` и `dt`,
описания начальных и граничных данных и необязательные настройки вывода.
Для константы и формулы `SourceFunction::evaluate(x, t)` возвращает значение.
Для кусочного источника сначала выбери сегмент по нужной координате и вызови
`Segment::evaluate(x, t)`. Формулы компилируются один раз при чтении.

## Как это связано с текущим CLI

- [`transport-cli`](../numerical-solver/docs/running.md#transport-cli) читает собственный TOML v1 через [TransportConfig.cpp](../numerical-solver/apps/transport-cli/config/TransportConfig.cpp). Он использует `toml.hpp` напрямую.
- [`cross-cli`](../numerical-solver/docs/running.md#cross-cli) читает параметры подвижной сетки через [CrossConfig.cpp](../numerical-solver/apps/cross-cli/CrossConfig.cpp).
- `solver-cli` запускает газовые задачи из `configs/toro_*.toml`. Их формат v3 и сеточный формат v4 читает `EulerConfig`.
- `ConfigProcessor` из этой папки читает волновой формат версии 1 и использует ExprTk для выражений.
- Волновой расчёт запускает `wave-cli` с `configs/wave_1d.toml`; он поддерживает
  закреплённые концы и источники `constant`/`function`.

`test.toml` — пример для ридера, а не готовый запуск через газовый CLI. Описание табличных данных или плагина ридер может прочитать, но загрузки CSV и запуска плагинов в нём нет.

[Как запустить тесты библиотеки](../numerical-solver/tests/README.md).

[Полная спецификация волнового TOML](toml_config_spec.md) — справочник. В ней есть и запланированные возможности; она не означает, что всё описанное уже реализовано.
