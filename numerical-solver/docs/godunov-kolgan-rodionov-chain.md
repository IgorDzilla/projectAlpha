# Цепочка вызовов: Годунов — Колган — Родионов (ГКР)

Этот маршрут относится к запуску `solver-cli` с `config_version = 4`, `solver.method = "finite_volume"` и `solver.scheme = "godunov_kolgan_rodionov"`. Ниже разобрана задача Римана при стандартных параметрах `--reconstruction primitive` и `--slope-scale 1`. Смежный маршрут: [схема Годунова — Колгана](godunov-kolgan-chain.md).

## От запуска до первого шага

1. [`main()`](../apps/solver-cli/main.cpp#L23) получает путь к TOML-файлу, вызывает [`readEulerConfig()`](../apps/solver-cli/main.cpp#L30) и при наличии `config.grid` выбирает [`runFiniteVolume()`](../apps/solver-cli/main.cpp#L64).
2. [`readEulerConfig()`](../apps/solver-cli/config/EulerConfig.cpp#L226) читает TOML и передаёт его в [`parseEulerConfig()`](../apps/solver-cli/config/EulerConfig.cpp#L117). Парсер проверяет метод, имя схемы и CFL; `godunov_kolgan_rodionov` находится среди допустимых значений [`solver.scheme`](../apps/solver-cli/config/EulerConfig.cpp#L166).
3. [`runFiniteVolume()`](../apps/solver-cli/FiniteVolumeRun.cpp#L112) создаёт сетку `mesh` ([строка 117](../apps/solver-cli/FiniteVolumeRun.cpp#L117)) и оператор `FiniteVolume` ([строка 122](../apps/solver-cli/FiniteVolumeRun.cpp#L122)). Внутри этого вызова [`makeScheme()`](../apps/solver-cli/FiniteVolumeRun.cpp#L22) создаёт объект `GodunovKolganRodionovScheme` ([строка 26](../apps/solver-cli/FiniteVolumeRun.cpp#L26)). Оператор сохраняет его как `scheme_` ([конструктор `FiniteVolume`](../src/methods/FiniteVolume.cpp#L21)).
4. [`RiemannProblem1D::initialState()`](../src/problems/RiemannProblem1D.cpp#L19) заполняет ячейки начальными средними консервативными величинами `U = (ρ, ρu, E)`. Затем `runFiniteVolume()` создаёт `ExplicitSolver` с интегратором `ExplicitEuler` ([строка 129](../apps/solver-cli/FiniteVolumeRun.cpp#L129)) и вызывает [`solver.run()`](../apps/solver-cli/FiniteVolumeRun.cpp#L209).

## Один шаг по времени

5. [`ExplicitSolver::run()`](../include/numerics/solvers/ExplicitSolver.hpp#L105) повторяет шаги до `tEnd`. Через [`maxTimeStep()`](../include/numerics/solvers/ExplicitSolver.hpp#L82) и [`ExplicitEuler::maxTimeStep()`](../include/numerics/integrators/ExplicitEuler.hpp#L14) вызывается [`FiniteVolume::maxExplicitEulerStep()`](../src/methods/FiniteVolume.cpp#L49). Он оценивает `dt = CFL · dx / max(|u| + a)` по физическим ячейкам. `run()` берёт минимум этого ограничения и времени до `tEnd` ([строка 125](../include/numerics/solvers/ExplicitSolver.hpp#L125)). Этот фактический `dt`, включая укороченный последний шаг, нужен предиктору ГКР.
6. [`ExplicitSolver::advance()`](../include/numerics/solvers/ExplicitSolver.hpp#L35) копирует `state_` в `candidate`. На [строке 41](../include/numerics/solvers/ExplicitSolver.hpp#L41) он вызывает `integrator_->advance(state_, *spatial_, dt)`, где `integrator_` — `ExplicitEuler`, а `spatial_` — `FiniteVolume`. Возвращённые поля записываются в `candidate` через [`replaceFields()`](../include/numerics/core/State.hpp#L136).
7. [`ExplicitEuler::advance()`](../include/numerics/integrators/ExplicitEuler.hpp#L26) создаёт буфер `rates` для `dU/dt` и вызывает [`spatial.evaluateForStep(state, dt, rates)`](../include/numerics/integrators/ExplicitEuler.hpp#L40). Это переход к расчёту потоков и реконструкции.
8. [`FiniteVolume::evaluateForStep()`](../src/methods/FiniteVolume.cpp#L75) переводит `U` каждой ячейки в примитивные переменные `(ρ, u, p)`. В массиве `padded` индексы `1..n` — физические ячейки, `0` и `n+1` — фиктивные ([строка 86](../src/methods/FiniteVolume.cpp#L86)). Граничные значения берутся из ближайших либо противоположных ячеек. Затем вызывается [`scheme_->prepare(padded, ..., dx, dt)`](../src/methods/FiniteVolume.cpp#L98).

## Где находятся три этапа ГКР

Обозначения: `U` — консервативные величины `(ρ, ρu, E)`, `W` — примитивные `(ρ, u, p)`, `delta` — ограниченный наклон `W`. [Описание алгоритма в материалах проекта](../../hw15-materials/s1-15a.html#gkr) также делит его на реконструкцию, предиктор и корректор.

| Этап | Что вычисляется | Где искать |
| --- | --- | --- |
| **1. Реконструкция на слое `n`** | Наклон `delta` и значения `W` на двух краях каждой ячейки | [`GodunovKolganRodionovScheme::edges()`, строки 78–79](../src/methods/EulerFaceScheme.cpp#L78); [`slope()` и `minmod()`](../include/numerics/methods/reconstruction/PrimitiveMinmod.hpp#L13); [`reconstruct()`](../src/methods/EulerFaceScheme.cpp#L10) |
| **2. Предиктор** | Физические потоки на краях, предварительное `U_pred` и промежуточное `W_half` | [`EulerFaceScheme.cpp`, строки 80–88](../src/methods/EulerFaceScheme.cpp#L80) |
| **3. Корректор** | Значения по обе стороны каждой грани на полушаге, решение задачи Римана, общий поток грани и окончательное `U_new` | [`reconstruct(half, delta, gas, variables_, replacements)`](../src/methods/EulerFaceScheme.cpp#L89) → [`prepare()`](../src/methods/EulerFaceScheme.cpp#L43) → [`GodunovFlux`](../include/numerics/methods/fluxes/GodunovFlux.hpp#L22) → [`FiniteVolume`](../src/methods/FiniteVolume.cpp#L114) → [`ExplicitEuler`](../include/numerics/integrators/ExplicitEuler.hpp#L47) |

Корректор не оформлен отдельным методом с именем `corrector`: он начинается в конце `GodunovKolganRodionovScheme::edges()` и завершается обновлением полей в `ExplicitEuler::advance()`.

### Этап 1. Реконструкция на текущем слое

9. [`EulerFaceScheme::prepare()`](../src/methods/EulerFaceScheme.cpp#L27) обходит физические ячейки. Для каждой берёт `prev`, `cell`, `next` и вызывает виртуальный [`edges()`](../src/methods/EulerFaceScheme.cpp#L39). Созданный ранее объект схемы направляет вызов в [`GodunovKolganRodionovScheme::edges()`](../src/methods/EulerFaceScheme.cpp#L73).
10. [`limitedIncrement()`](../src/methods/EulerFaceScheme.cpp#L78) находит `delta`. В режиме `primitive` она вызывает [`slope()`](../include/numerics/methods/reconstruction/EulerReconstruction.hpp#L34). В [`PrimitiveMinmod.hpp`](../include/numerics/methods/reconstruction/PrimitiveMinmod.hpp#L13) `minmod()` применяется отдельно к плотности, скорости и давлению; на экстремуме соответствующий наклон становится нулём.
11. [`reconstruct(cell, delta, gas, variables_, replacements)`](../src/methods/EulerFaceScheme.cpp#L79) строит внутренние значения на краях ячейки в момент `tⁿ`:

    ```text
    pair.left  = W_iⁿ − 0.5 · delta_i   (левый край ячейки i)
    pair.right = W_iⁿ + 0.5 · delta_i   (правый край ячейки i)
    ```

    [`reconstruct()`](../src/methods/EulerFaceScheme.cpp#L10) через [`reconstructedEdge()`](../include/numerics/methods/reconstruction/EulerReconstruction.hpp#L56) вызывает [`edge()`](../include/numerics/methods/reconstruction/PrimitiveMinmod.hpp#L33). При неположительной плотности или давлении хотя бы на одном краю [оба края получают состояние центра](../src/methods/EulerFaceScheme.cpp#L19). Счётчик `replacements` учитывает каждый недопустимый край.

### Этап 2. Предиктор внутри каждой ячейки

12. [`gas.physicalFlux(pair.left/right)`](../src/methods/EulerFaceScheme.cpp#L80) вычисляет два физических потока **из состояний одной ячейки**. По их разности строится предварительное консервативное состояние на конец шага ([строки 81–84](../src/methods/EulerFaceScheme.cpp#L81)):

    ```text
    U_pred = U_iⁿ − (dt/dx) · (F(pair.right) − F(pair.left))
    ```

    Это вспомогательный прогноз: в `state_` он не записывается. На этом этапе задача Римана не решается, а потоки на общей грани у двух соседей могут различаться.
13. [`gas.toPrimitive(predicted)`](../src/methods/EulerFaceScheme.cpp#L85) переводит `U_pred` в `W_pred`. [Строки 86–88](../src/methods/EulerFaceScheme.cpp#L86) берут полусумму примитивных состояний:

    ```text
    W_half = 0.5 · (W_iⁿ + W_pred)
    ```

    `W_half` — приближение состояния ячейки на `tⁿ + dt/2`. Здесь используется тот же фактический `dt`, который выбрал временной цикл, включая укороченный последний шаг.

### Этап 3. Корректор: грань, задача Римана, новый слой

14. [`reconstruct(half, delta, gas, variables_, replacements)`](../src/methods/EulerFaceScheme.cpp#L89) строит значения на краях ячейки уже для половины временного шага. Наклон `delta` остаётся от этапа 1. [`prepare()`](../src/methods/EulerFaceScheme.cpp#L43) соединяет значения соседних ячеек в пару `left/right` для каждой общей грани.
15. [`FiniteVolume::evaluateForStep()`](../src/methods/FiniteVolume.cpp#L114) передаёт эту пару в [`GodunovFlux::operator()`](../include/numerics/methods/fluxes/GodunovFlux.hpp#L22). Тот вызывает [`ExactEulerRiemannSolver::solve()`](../src/methods/riemann/ExactEulerRiemannSolver.cpp#L255), выбирает состояние на неподвижной грани (`S = 0`) и вычисляет **один общий численный поток** для соседних ячеек.
16. [`FiniteVolume`](../src/methods/FiniteVolume.cpp#L124) составляет правую часть `rates_i = (F_left − F_right) / dx`. [`ExplicitEuler::advance()`](../include/numerics/integrators/ExplicitEuler.hpp#L47) завершает корректор, вычисляя `U_iⁿ⁺¹ = U_iⁿ + dt · rates_i`. В отличие от вспомогательного `U_pred`, это окончательное консервативное обновление.
17. [`ExplicitSolver::advance()`](../include/numerics/solvers/ExplicitSolver.hpp#L41) записывает новые поля в `candidate`, задаёт время, проверяет состояние и принимает его как `state_` ([строка 45](../include/numerics/solvers/ExplicitSolver.hpp#L45)). Это управление временным циклом после численного корректора.

## Завершение расчёта

После достижения `tEnd` [`runFiniteVolume()`](../apps/solver-cli/FiniteVolumeRun.cpp#L234) рассчитывает эталонную плотность для диагностики при свободных границах или нулевой длительности расчёта. При включённом выводе решатель сохраняет [начальный](../apps/solver-cli/FiniteVolumeRun.cpp#L194) и [конечный](../apps/solver-cli/FiniteVolumeRun.cpp#L213) слои в CSV. С флагом `--history` [наблюдатель](../apps/solver-cli/FiniteVolumeRun.cpp#L198) дополнительно записывает диагностику и выбранные промежуточные слои. Эталонная плотность не участвует в этапах ГКР.
