# Газовая модель и решатели Римана

[Карта модулей](README.md) · [Конфигурация CLI](running.md) · [Сеточная схема](grid.md)

## Состояние газа

| Тип | Поля | Где используется |
| --- | --- | --- |
| `EulerPrimitiveState` | `density = ρ`, `velocity = u`, `pressure = p` | Вход локальной задачи и результат `sample()` |
| `EulerConservativeState` | `density = ρ`, `momentum = ρu`, `energy = E` | Обновление средних по ячейкам |
| `EulerFlux` | Потоки массы, импульса и энергии | Поток через грань |

Здесь `E` — полная энергия на единицу объёма, а `e` — удельная внутренняя энергия.

```text
E = p/(γ−1) + ρu²/2
p = (γ−1)·(E − ρu²/2)
F = (ρu, ρu²+p, u(E+p))
e = p/((γ−1)ρ),  a = √(γp/ρ)
```

[`EulerEquations`](../include/numerics/models/EulerEquations.hpp) хранит `gamma`, выполняет преобразования `toConservative()` и `toPrimitive()`, вычисляет `soundSpeed()` и `physicalFlux()`. Для примитивных величин проверяются конечность чисел и положительность `ρ,p`.

[`EulerState.hpp`](../include/numerics/models/EulerState.hpp) связывает физику с сеткой. `validateEulerLayout()` ожидает три поля в порядке `density, momentum, energy` и размещение `CellAverage`. `eulerCell(state, i)` собирает из них одно консервативное состояние.

## Один распад разрыва

Пример использует цель `numerics` и входные состояния задачи Сода:

```cpp
#include "numerics/methods/riemann/ExactEulerRiemannSolver.hpp"

const ExactEulerRiemannSolver solver(1.4);
const EulerPrimitiveState left{1.0, 0.0, 1.0};
const EulerPrimitiveState right{0.125, 0.0, 0.1};
const RiemannSolution solution = solver.solve(left, right);

const double xi = (0.6 - 0.5) / 0.25;
const EulerPrimitiveState atPoint = solver.sample(solution, xi);
```

В примере обе строки вызова находятся внутри функции пользователя. `solve()` принимает два исходных состояния, а `sample()` принимает уже готовый результат и луч `xi = (x−x0)/(t−t0)`. Для Сода `solution.pStar ≈ 0.30313`, а при `xi = 0.4` получается левая звёздная область с плотностью около `0.42632`.

| Поле результата | Смысл |
| --- | --- |
| `left`, `right`, `starLeft`, `starRight` | Два исходных и два промежуточных состояния |
| `pStar`, `uStar` | Общие давление и скорость между внешними волнами |
| `leftWave`, `rightWave` | Тип и скорости головы и хвоста. Для удара обе скорости совпадают. |
| `contactSpeed` | Скорость контакта, равная `uStar` |
| `guessType`, `initialPressure`, `iterations`, `relativePressureChange` | Диагностика поиска давления |
| `gamma`, `signalSpeed` | Показатель адиабаты и верхняя оценка модуля скорости сигнала для потока Годунова |

GUESSP выбирает начальное давление. Ньютон уточняет `pStar`, пока `2·|pNew−pOld|/(pNew+pOld)` меньше `pressureRtol`. По умолчанию допуск равен `1e-6`, предел — 100 итераций. Тип внешней волны определяется сравнением найденного `pStar` с исходным давлением своей стороны. На контакте `sample()` выбирает левое звёздное состояние.

При вакууме или несходимости `solve()` выбрасывает исключение. Для серии точек переиспользуй один `RiemannSolution` и тот же `gamma`. Начальный слой при `t=t0` задаётся двумя исходными состояниями напрямую.

[Заголовок решателя](../include/numerics/methods/riemann/ExactEulerRiemannSolver.hpp) · [Реализация](../src/methods/riemann/ExactEulerRiemannSolver.cpp)

## Поток на грани

Обе реализации [`RiemannFlux`](../include/numerics/methods/fluxes/RiemannFlux.hpp) принимают примитивные состояния слева и справа. Вызов `operator()` возвращает `FaceFluxResult` с потоком и оценкой скорости сигнала.

- [`GodunovFlux`](../include/numerics/methods/fluxes/GodunovFlux.hpp) вызывает `solve()`, берёт состояние через `sample(solution, 0.0)` и вычисляет физический поток.
- [`RoeRiemannSolver`](../src/methods/riemann/RoeRiemannSolver.cpp) вычисляет полусумму двух физических потоков и вычитает диссипацию трёх волн. По умолчанию энтропийная поправка действует на акустические волны. Вариант `RoeRiemannSolver(gamma, false)` отключает её. Метод `flux(left, right)` возвращает только `EulerFlux`.

[Пример запуска и ограничение на сильном разрежении](../../README.md#поток-роу-на-сетке)
