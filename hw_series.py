"""Раздел 7. Реестр расчётов четырёх ДЗ, готовность по таблице и рисунки results/hw/."""
import argparse
import csv

import check_zachet as rules
import timing
import zachet_table as z
from hw_plan import (FIGURES, GAS, HW, REPORTS, case_folder, extras, hw_folder,
                     literal, registry, shared)
from plot_hw import plot

def read_rows(path):
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as f:
        return [{k.lower(): v for k, v in row.items()} for row in csv.DictReader(f)]


def present(rows, run):
    want = dict(scheme=run.scheme, flux=run.flux, test=run.test, n=run.N, cfl=run.CFL, t_end=run.t_end)
    return any(all(row.get(k) == v if isinstance(v, str) else
                   abs(rules.number(row.get(k)) - v) < 1e-12 for k, v in want.items())
               for row in rows)


def checked_run(folder, config):
    if z.toml(folder).read_text() != config:
        raise ValueError(f"{folder}: изменились параметры, повторите make hw-run")
    meta = dict(line.split("=", 1) for line in (folder / "run.txt").read_text().splitlines())
    timing.check_case(meta, folder, timing.read_machine(z.RAW / "machine.txt"))
    if meta["status"] != "complete" or not (folder / "solution.csv").is_file():
        raise ValueError(f"{folder}: неполные данные")
    return meta


def transport_config(run):
    """Конфигурация transport-cli: recon_sin — только реконструкция (t_end = 0)."""
    hopf = run.test == "hopf"
    profile = {"lin_sine": "sine", "recon_sin": "sine", "hopf": "hopf_sine"}.get(run.test, "composite")
    problem = ('type = "hopf_1d"\n' if hopf else
               'type = "linear_transport_1d"\n[parameters]\nspeed = 1.0\n')
    options = "".join(f"{k} = {literal(v)}\n" for k, v in run.options)
    return f"""config_version = 1
[problem]
{problem}[domain]
x = [0.0, 1.0]
t = [0.0, {run.t_end}]
[grid]
cells = {run.N}
[initials]
type = "{profile}"
[boundaries]
type = "periodic"
[solver]
scheme = "{run.scheme}"
cfl = {run.CFL or .5}
{options}"""


def hw_transport(names):
    """Расчёты transport-cli: перенос, Хопф, реконструкция синусоиды. Участки adv_* — один запуск."""
    runs = {}
    for r in registry():
        if r.hw in names and r.test not in GAS:
            test = "composite" if r.test.startswith("adv_") else r.test
            runs.setdefault((r.hw, r.scheme, test, r.N, r.CFL, r.options), []).append(r)
    return runs


def run_transport(names):
    for (hw, scheme, test, n, cfl, options), runs in hw_transport(names).items():
        folder = case_folder(hw, scheme, test, n, cfl, options)
        z.calculate_case(folder, transport_config(runs[0]), "transport-cli")
        print(folder.relative_to(z.RAW))


def transport_rows(names):
    """Строки таблицы из run.txt и solution.csv; L1 = Σ|e|/N на области длины 1."""
    for (hw, scheme, test, n, cfl, options), runs in hw_transport(names).items():
        folder = case_folder(hw, scheme, test, n, cfl, options)
        meta = checked_run(folder, transport_config(runs[0]))
        if meta["scheme"] != scheme or int(meta["cells"]) != n:
            raise ValueError(f"{folder}: другие параметры")
        with (folder / "solution.csv").open() as f:
            final = [r for r in csv.DictReader(f) if float(r["time"]) == runs[0].t_end]
        if runs[0].test != "recon_sin" and len(final) != n:
            raise ValueError(f"{folder}: неполный последний слой")
        for r in runs:
            if r.test == "recon_sin":
                l1, linf, steps = meta["recon_L1"], meta["recon_Linf"], 0
            else:
                region = [row for row in final if r.test != "adv_step" or float(row["x"]) < .4]
                region = [row for row in region if r.test != "adv_sin2" or float(row["x"]) > .4]
                errors = [float(row["error"]) for row in region]
                l1, linf, steps = sum(errors) / n, max(errors), meta["accepted_steps"]
            cpu = float(meta["integration_seconds"])
            yield r, dict(zip(z.FIELDS, (*r.key, l1, linf, cpu, steps, meta["TV_growth"])))


def hw_gas(names):
    """Газовые расчёты ДЗ, которых нет в серии раздела 6."""
    reused = shared()
    # Вариант с ключами [solver] считается отдельно, даже если ключ таблицы совпадает с разделом 6.
    return [r for r in registry() if r.hw in names and r.test in GAS
            and (r.options or r.key not in reused)]


def status():
    table = read_rows(z.TABLE)
    reused = shared()
    lines = ["# Готовность раздела 7", "",
             f"Источник — {z.TABLE.relative_to(z.ROOT)}. Пороги — zachet_rules.json.", ""]
    summary = []
    for hw, item in REPORTS.items():
        runs = [r for r in registry() if r.hw == hw]
        main = [r for r in runs if r.table]
        missing = [r for r in main if not present(table, r)]
        extra = read_rows(HW / hw / "extra.csv")
        aux = [r for r in runs if not r.table]
        aux_missing = [r for r in aux if not any(
            row.get("options") == extras(r) and present([row], r) for row in extra)]
        checks = [rules.numeric(c, table) for c in rules.RULES[item]["checks"]]
        pdf = (z.ROOT / "hw" / f"{hw}.pdf").is_file()
        pictures = [name for name in FIGURES[hw] if not (HW / hw / f"{name}.png").is_file()]
        passed = sum(ok for ok, _ in checks)
        summary.append(f"{item} {hw}: строк {len(main)-len(missing)}/{len(main)}, "
                       f"вспомогательных {len(aux)-len(aux_missing)}/{len(aux)}, "
                       f"контроль {passed}/{len(checks)}, рисунков {len(FIGURES[hw])-len(pictures)}"
                       f"/{len(FIGURES[hw])}, PDF {'есть' if pdf else 'нет'}")
        lines += [f"## {item} {hw}", "", summary[-1], ""]
        lines += [f"- [{'x' if ok else ' '}] {note}" for ok, note in checks]
        groups = {}
        for r in missing:
            source = "make run" if r.key in reused else "hw_series.py"
            groups.setdefault((source, r.scheme, r.test, r.CFL), []).append(r.N)
        lines += [f"- [ ] нет {s} {t}, CFL={c:g}, N={', '.join(map(str, ns))} — {src}"
                  for (src, s, t, c), ns in groups.items()]
        lines += [f"- [ ] вспомогательный {r.scheme} {r.test} N={r.N} CFL={r.CFL:g} {extras(r)}"
                  for r in aux_missing]
        lines += [f"- [ ] рисунок results/hw/{hw}/{name}.png" for name in pictures]
        lines += ["" if pdf else f"- [ ] hw/{hw}.pdf", ""]
    HW.mkdir(parents=True, exist_ok=True)
    (HW / "status.md").write_text("\n".join(lines), encoding="utf-8")
    print(*summary, HW / "status.md", sep="\n")


def gas_config(run):
    internal = z.CATALOG[run.scheme.removesuffix("_k0")].internal
    text = z.config_text(z.problem(run.test, run.flux), run.N, internal, run.CFL)
    # Ключи схемы относятся к [solver], а не к следующей за ним [solver.exact].
    options = "".join(f"{k} = {literal(v)}\n" for k, v in run.options)
    return text.replace(f"cfl = {run.CFL}\n", f"cfl = {run.CFL}\n{options}", 1)


def run_gas(names):
    for r in hw_gas(names):
        folder = hw_folder(r)
        folder.mkdir(parents=True, exist_ok=True)
        failed = folder / "failed.txt"
        failed.unlink(missing_ok=True)
        try:
            z.calculate_case(folder, gas_config(r))
        except ValueError as error:
            if not r.may_fail or "positive finite density/pressure" not in str(error):
                raise
            failed.write_text(str(error).removeprefix(f"{folder}: ") + "\n", encoding="utf-8")
            (folder / "run.txt").unlink(missing_ok=True)
        print(folder.relative_to(z.RAW), "— отказ" if failed.exists() else "")


def collect_gas(names):
    fresh, extra = [], {}
    for r, row in transport_rows(names):
        if r.table:
            fresh.append(row)
        else:
            extra.setdefault(r.hw, []).append(dict(row, options=extras(r)))
    for r in hw_gas(names):
        folder = hw_folder(r)
        if r.may_fail and (folder / "failed.txt").is_file():
            row = dict.fromkeys(z.FIELDS, "") | dict(zip(z.FIELDS, r.key))
            error = (folder / "failed.txt").read_text(encoding="utf-8").strip()
            extra.setdefault(r.hw, []).append(dict(row, options=extras(r), error=error))
            continue
        meta = checked_run(folder, gas_config(r))
        if (meta["scheme"] != r.scheme.removesuffix("_k0") or meta["flux"] != r.flux
                or int(meta["cells"]) != r.N
                or float(meta["cfl"]) != r.CFL or float(meta["final_time"]) != r.t_end):
            raise ValueError(f"{folder}: незавершённый расчёт или другие параметры")
        length = float(meta["x_max"]) - float(meta["x_min"])
        row = dict(zip(z.FIELDS, (*r.key, length * float(meta["epsilon_n"]), meta["linf"],
                                  meta["integration_seconds"], meta["accepted_steps"], "")))
        if r.table:
            fresh.append(row)
        else:
            extra.setdefault(r.hw, []).append(dict(row, options=extras(r)))
    if fresh:
        z.update(z.TABLE, fresh)
    for hw, rows in extra.items():
        (HW / hw).mkdir(parents=True, exist_ok=True)
        with (HW / hw / "extra.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=[*z.FIELDS, "options", "error"], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print(f"В таблицу: {len(fresh)}, вспомогательных: {sum(map(len, extra.values()))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["status", "run", "calculate", "collect", "plot"])
    parser.add_argument("--hw", nargs="+", choices=list(REPORTS), default=list(REPORTS))
    args = parser.parse_args()
    if args.action in ("run", "calculate"):
        run_transport(args.hw)
        run_gas(args.hw)
        if "maccormack" in args.hw:
            from hw_maccormack import pressure_history
            pressure_history(z.RAW / "diagnostics")
    if args.action in ("run", "collect"):
        collect_gas(args.hw)
    if args.action in ("run", "collect", "plot"):
        plot(args.hw, read_rows(z.TABLE))
    if args.action != "calculate":
        status()
