# Цепочка вызовов: Годунов — Колган (ГК)

Этот маршрут относится к запуску `solver-cli` с `config_version = 4`, `solver.method = "finite_volume"` и `solver.scheme = "godunov_kolgan"`. Ниже разобрана задача Римана при стандартных параметрах `--reconstruction primitive` и `--slope-scale 1`. Смежный маршрут: [схема Годунова — Колгана — Родионова](godunov-kolgan-rodionov-chain.md).

## От запуска до первого шага

1. [`main()`](../apps/solver-cli/main.cpp#L23) получает путь к TOML-файлу, вызывает [`readEulerConfig()`](../apps/solver-cli/main.cpp#L30) и при наличии `config.grid` выбирает [`runFiniteVolume()`](../apps/solver-cli/main.cpp#L64).
2. [`readEulerConfig()`](../apps/solver-cli/config/EulerConfig.cpp#L226) читает TOML и передаёт его в [`parseEulerConfig()`](../apps/solver-cli/config/EulerConfig.cpp#L117). Парсер проверяет метод, имя схемы и CFL; `godunov_kolgan` находится среди допустимых значений [`solver.scheme`](../apps/solver-cli/config/EulerConfig.cpp#L166).
3. [`runFiniteVolume()`](../apps/solver-cli/FiniteVolumeRun.cpp#L112) создаёт сетку `mesh` ([строка 117](../apps/solver-cli/FiniteVolumeRun.cpp#L117)) и оператор `FiniteVolume` ([строка 122](../apps/solver-cli/FiniteVolumeRun.cpp#L122)). Внутри этого вызова [`makeScheme()`](../apps/solver-cli/FiniteVolumeRun.cpp#L22) создаёт объект `GodunovKolganScheme` ([строка 25](../apps/solver-cli/FiniteVolumeRun.cpp#L25)). Оператор сохраняет его как `scheme_` ([конструктор `FiniteVolume`](../src/methods/FiniteVolume.cpp#L21)).
4. [`RiemannProblem1D::initialState()`](../src/problems/RiemannProblem1D.cpp#L19) заполняет ячейки начальными средними консервативными величинами `U = (ρ, ρu, E)`. Затем `runFiniteVolume()` создаёт `ExplicitSolver` с интегратором `ExplicitEuler` ([строка 129](../apps/solver-cli/FiniteVolumeRun.cpp#L129)) и вызывает [`solver.run()`](../apps/solver-cli/FiniteVolumeRun.cpp#L209).

## Один шаг по времени

5. [`ExplicitSolver::run()`](../include/numerics/solvers/ExplicitSolver.hpp#L105) повторяет шаги до `tEnd`. Через [`maxTimeStep()`](../include/numerics/solvers/ExplicitSolver.hpp#L82) и [`ExplicitEuler::maxTimeStep()`](../include/numerics/integrators/ExplicitEuler.hpp#L14) вызывается [`FiniteVolume::maxExplicitEulerStep()`](../src/methods/FiniteVolume.cpp#L49). Он оценивает `dt = CFL · dx / max(|u| + a)` по физическим ячейкам. `run()` берёт минимум этого ограничения и времени до `tEnd` ([строка 125](../include/numerics/solvers/ExplicitSolver.hpp#L125)).
6. [`ExplicitSolver::advance()`](../include/numerics/solvers/ExplicitSolver.hpp#L35) сначала копирует текущее состояние `state_` в `candidate`. На [строке 41](../include/numerics/solvers/ExplicitSolver.hpp#L41) он вызывает `integrator_->advance(state_, *spatial_, dt)`, где `integrator_` — `ExplicitEuler`, а `spatial_` — `FiniteVolume`. Возвращённые поля записываются в `candidate` через [`replaceFields()`](../include/numerics/core/State.hpp#L136).
7. [`ExplicitEuler::advance()`](../include/numerics/integrators/ExplicitEuler.hpp#L26) создаёт буфер `rates` для `dU/dt` и вызывает [`spatial.evaluateForStep(state, dt, rates)`](../include/numerics/integrators/ExplicitEuler.hpp#L40). Это переход к расчёту потоков и реконструкции.
8. [`FiniteVolume::evaluateForStep()`](../src/methods/FiniteVolume.cpp#L75) переводит `U` каждой ячейки в примитивные переменные `(ρ, u, p)`. В массиве `padded` индексы `1..n` — физические ячейки, `0` и `n+1` — фиктивные ([строка 86](../src/methods/FiniteVolume.cpp#L86)). Граничные значения берутся из ближайших либо противоположных ячеек в зависимости от условия. Затем вызывается [`scheme_->prepare(padded, ..., dx, dt)`](../src/methods/FiniteVolume.cpp#L98).

## Реконструкция ГК

9. [`EulerFaceScheme::prepare()`](../src/methods/EulerFaceScheme.cpp#L27) обходит физические ячейки. Для ячейки `i` берёт `prev`, `cell`, `next` и вызывает виртуальный [`edges()`](../src/methods/EulerFaceScheme.cpp#L39). Поскольку `makeScheme()` создал `GodunovKolganScheme`, выполняется [`GodunovKolganScheme::edges()`](../src/methods/EulerFaceScheme.cpp#L62).
10. Приращение и состояния на краях вычисляются в [строках 66–67](../src/methods/EulerFaceScheme.cpp#L66):

    ```cpp
    const auto delta = reconstruction::limitedIncrement(prev, cell, next, gas, variables_, slopeScale_);
    return reconstruct(cell, delta, gas, variables_, replacements);
    ```

    [`limitedIncrement()`](../include/numerics/methods/reconstruction/EulerReconstruction.hpp#L30) выбирает переменные реконструкции. В режиме `primitive` функция [`slope()`](../include/numerics/methods/reconstruction/PrimitiveMinmod.hpp#L23) вычисляет наклон `delta` отдельно для `ρ`, `u` и `p`. Для каждой компоненты [`minmod()`](../include/numerics/methods/reconstruction/PrimitiveMinmod.hpp#L13) берёт меньшее по модулю из двух однонаправленных приращений; при смене знака возвращает ноль.
11. [`reconstruct()`](../src/methods/EulerFaceScheme.cpp#L10) через [`reconstructedEdge()`](../include/numerics/methods/reconstruction/EulerReconstruction.hpp#L56) вызывает [`edge()`](../include/numerics/methods/reconstruction/PrimitiveMinmod.hpp#L33) дважды и получает состояния текущей ячейки у её границ:

    ```text
    край слева  = cell − 0.5 · delta
    край справа = cell + 0.5 · delta
    ```

    Если хотя бы на одном краю плотность или давление неположительны, [оба края получают состояние центра](../src/methods/EulerFaceScheme.cpp#L19). Счётчик `replacements` учитывает каждый недопустимый край. Например, при плотностях соседних ячеек `1.5`, `2.0`, `2.5` наклон равен `0.5`, а плотность на правом краю средней ячейки равна `2.25`.
12. [`prepare()`](../src/methods/EulerFaceScheme.cpp#L43) помещает правый край левой ячейки и левый край правой ячейки по разные стороны их общей грани. После обработки граничных граней он возвращает `n+1` пар состояний в `FiniteVolume`.

## Поток и новый слой

13. [`FiniteVolume::evaluateForStep()`](../src/methods/FiniteVolume.cpp#L114) передаёт каждую пару состояний грани в [`GodunovFlux::operator()`](../include/numerics/methods/fluxes/GodunovFlux.hpp#L22). Тот вызывает [`ExactEulerRiemannSolver::solve()`](../src/methods/riemann/ExactEulerRiemannSolver.cpp#L255), выбирает состояние на неподвижной грани и возвращает поток. Затем `FiniteVolume` вычисляет для каждой ячейки [`dU/dt = (F_left − F_right) / dx`](../src/methods/FiniteVolume.cpp#L124).
14. [`ExplicitEuler::advance()`](../include/numerics/integrators/ExplicitEuler.hpp#L43) применяет `U_new = U_old + dt · dU/dt` и возвращает новые поля. [`ExplicitSolver::advance()`](../include/numerics/solvers/ExplicitSolver.hpp#L41) записывает их в `candidate`, задаёт новое время, проверяет состояние и только после этого принимает его как `state_` ([строка 45](../include/numerics/solvers/ExplicitSolver.hpp#L45)). Цикл переходит к следующему шагу.
15. После достижения `tEnd` [`runFiniteVolume()`](../apps/solver-cli/FiniteVolumeRun.cpp#L234) рассчитывает эталонную плотность для диагностики при свободных границах или нулевой длительности расчёта. При включённом выводе решатель сохраняет [начальный](../apps/solver-cli/FiniteVolumeRun.cpp#L194) и [конечный](../apps/solver-cli/FiniteVolumeRun.cpp#L213) слои в CSV. С флагом `--history` [наблюдатель](../apps/solver-cli/FiniteVolumeRun.cpp#L198) дополнительно записывает диагностику и выбранные промежуточные слои. Эталонная плотность не участвует в обновлении ячеек.

**Особенность ГК:** параметр `dt/dx` доходит до `edges()`, но [его реализация](../src/methods/EulerFaceScheme.cpp#L62) не использует этот параметр. Состояния граней восстанавливаются из текущего слоя без прогноза на половину шага.
