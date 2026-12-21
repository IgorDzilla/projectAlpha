"""Локальная проверка разделов 1–8. Правила курса от 21.12.2026."""
import argparse
import csv
import itertools
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RULES = json.loads((ROOT / "zachet_rules.json").read_text())
EXT = tuple(".cpp .cc .cxx .c .h .hpp .hh .py .f90 .cmake .txt .sh .ini .slurm .pbs .yml .yaml".split())
TITLES = [
    "README|Сборка|Входной файл|Общий запуск|Кластер|Обработка|Сводная таблица|Тесты",
    "Классические схемы|TVD|Сходимость переноса|Изменение TV|Рисунки",
    "Шаг креста|Вязкость|Энергия|Серии креста",
    "Точный поток|Роу|Ошер|HLL|HLLC|Выбор потока|Сравнение потоков",
    "Годунов|ГК|ГКР|Семёнов|ENO-3|WENO-5|SSP РК-3|Характеристики|Мак-Кормак|CFL|Границы",
    "Гладкая волна|Сод|Торо|Сходимость на Соде|Время|Ошибка и время|Выводы",
    "ДЗ ENO-3|ДЗ WENO-5|ДЗ Семёнова|ДЗ Мак-Кормака",
    "Конспекты|Авторы|Защита",
]
NAMES = {f"{i}.{j}": title for i, group in enumerate(TITLES, 1)
         for j, title in enumerate(group.split("|"), 1)}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode(errors="replace")


def snapshot(head):
    if head:
        paths = git("ls-tree", "-rz", "--name-only", "HEAD")
    else:
        paths = git("ls-files", "-z", "--cached", "--others", "--exclude-standard")
    files, code = set(), {}
    for path in sorted(set(paths.split("\0")) - {""}):
        local = ROOT / path
        if not head and (local.is_symlink() or not local.is_file()):
            continue
        files.add(path)
        name = path.lower()
        if (len(code) >= 400 or not name.endswith(EXT) or name.startswith("results/")
                or re.search(r"(^|/)(build|cmake-build[^/]*|third_party|external|extern|vendor|\.git)/", name)):
            continue
        size = int(git("cat-file", "-s", "HEAD:" + path)) if head else local.stat().st_size
        if size <= 800000:
            code[path] = git("show", "HEAD:" + path) if head else local.read_text(errors="replace")
    table = "results/table.csv"
    text = ""
    if table in files:
        text = git("show", "HEAD:" + table) if head else (ROOT / table).read_text(errors="replace")
    return files, code, text


def matches(files, pattern):
    expr = re.escape(pattern).replace(r"\*\*/", ".*").replace(r"\*\*", ".*").replace(r"\*", "[^/]*")
    return sorted(f for f in files if re.fullmatch(expr, f, re.I))


def number(value):
    try:
        n = float(str(value).replace(",", "."))
        return n if math.isfinite(n) else math.nan
    except ValueError:
        return math.nan


def describe(where):
    return ", ".join(f"{k}={v}" for k, v in where.items())


def select(rows, where):
    def same(actual, want):
        if isinstance(want, int):
            return abs(number(actual) - want) < 1e-9
        return actual.lower() == want.lower()
    return [r for r in rows if all(same(r.get(k.lower(), ""), v) for k, v in where.items())]


def numeric(rule, rows):
    kind = rule["type"]
    where = rule.get("where", {})
    label = describe(where)
    data = select(rows, where)
    if kind == "rows":
        need = rule["need"]
        combos = [dict(zip(need, values)) for values in itertools.product(*need.values())]
        missing = [describe(c) for c in combos if not select(data, c)]
        note = f"{label} — есть {len(combos)-len(missing)} из {len(combos)}"
        if missing:
            note += ". Нет " + " / ".join(missing)
        return not missing, note
    key = rule["field"].lower()
    values = [number(r.get(key)) for r in data]
    if kind == "colpos":
        bad = [str(i) for i, v in enumerate(values, 1) if not v > 0]
        return bool(data) and not bad, f"{key} > 0, строк {len(data)}" + (
            ". Ошибка в записях " + ", ".join(bad) if bad else "")
    if kind == "order":
        pairs = sorted(((number(r.get("n")), v) for r, v in zip(data, values)
                        if v > 0 and number(r.get("n")) > 0), key=lambda x: x[0])
        if len(pairs) < 2:
            return False, label + " — нужны две сетки с положительной ошибкой"
        (a, x), (b, y) = pairs[-2:]
        if a == b:
            return False, f"{label} — повтор N={b:g}, порядок не определён"
        value = math.log(x/y) / math.log(b/a) if x/y > 0 else -math.inf
        label += f", N={a:g}→{b:g}, p"
    elif kind == "value":
        if not values:
            bounds = "".join(f" {sign} {rule[k]:g}" for k, sign in (("min", "≥"), ("max", "≤"))
                             if rule.get(k) is not None)
            return False, f"{label} — нет строки для {rule['field']}{bounds}"
        value = values[0]
        if len(values) > 1:
            label += f", взята первая из {len(values)} строк"
        label += ", " + rule["field"]
    else:
        raise ValueError(kind)
    ok = math.isfinite(value)
    note = f"{label} = {value:.6g}"
    for bound, sign in (("min", "≥"), ("max", "≤")):
        limit = rule.get(bound)
        if limit is not None:
            ok &= value >= limit if bound == "min" else value <= limit
            note += f" (нужно {sign} {limit:g})"
    return ok, note


def audit(files, code, text, members, authors):
    markers = defaultdict(list)
    for path, content in code.items():
        for line, s in enumerate(content.splitlines(), 1):
            for name in re.findall(r"CHECK\s*:\s*([A-Z][A-Z0-9_]*)", s):
                markers[name].append(f"{path}:{line}")
    lines = [s for s in text.lstrip("\ufeff").splitlines() if s.strip() and not s.lstrip().startswith("#")]
    sep = ";" if lines and ";" in lines[0] and "," not in lines[0] else ","
    reader = csv.reader(lines, delimiter=sep)
    cols = [c.strip().lower() for c in next(reader, [])]
    rows = [dict(zip(cols, (v.strip() for v in row))) for row in reader]
    result = {}
    for n, rule in RULES.items():
        checks = []
        if not rule:
            result[n] = ("Вручную", [])
            continue
        for marker in rule.get("markers", []):
            found = markers.get(marker, [])
            checks.append((bool(found), marker + " — " + (", ".join(found) or "не найден")))
        patterns = rule.get("files", [])
        if rule.get("anyFile"):
            checks.append((any(matches(files, p) for p in patterns), " или ".join(patterns)))
        else:
            for path in patterns:
                checks.append((bool(matches(files, path)), path))
        if rule.get("authors"):
            checks.append((len(authors) >= members, f"Имен в последних 100 коммитах — {len(authors)}, минимум {members}. Сверить с GitHub вручную."))
        for c in rule.get("checks", []):
            if c["type"] == "count":
                total = len(matches(files, c["files"]))
                checks.append((total >= members, f"{c['files']} — {total}, минимум {members}"))
            elif c["type"] == "grep":
                hit = next((p for p, s in code.items() if re.search(c["re"], s, re.I)), None)
                checks.append((bool(hit), hit or "Не найдено " + c["re"]))
            elif c["type"] == "cols":
                missing = [k for k in c["cols"] if k.lower() not in cols]
                checks.append((not missing, "Нет столбцов " + ", ".join(missing) if missing else f"Все столбцы, строк {len(rows)}"))
            else:
                checks.append(numeric(c, rows))
        passed = sum(ok for ok, _ in checks)
        status = "Прошёл" if passed == len(checks) else "Частично" if passed else "Не прошёл"
        result[n] = status, checks
    return result, markers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--head", action="store_true", help="только файлы последнего коммита")
    parser.add_argument("--strict", action="store_true", help="код 1 при непройденных автопроверках")
    parser.add_argument("--members", type=int, help="число участников для 8.1 и 8.2")
    args = parser.parse_args()
    if args.members is not None and args.members < 1:
        parser.error("--members должен быть положительным")
    authors = set(git("log", "-100", "--format=%an").splitlines())
    result, markers = audit(*snapshot(args.head), args.members or 1, authors)
    counts = Counter(status for status, _ in result.values())
    summary = " · ".join(f"{s} — {counts[s]}" for s in ("Прошёл", "Частично", "Не прошёл", "Вручную"))
    rev = git("rev-parse", "--short", "HEAD").strip()
    source = f"HEAD {rev}" if args.head else f"Рабочая копия на базе {rev}, включая новые файлы вне .gitignore"
    out = ["# Автопроверка зачёта", "", source, "", summary, "",
           "[Чек-лист курса](https://polinakozhurina.github.io/cfd-course/sem1/zachet.html) · правила от 21.12.2026", "",
           "Проверены формальные признаки. Наличие маркера или файла не подтверждает реализацию.",
           "Для 8.2 использованы локальные имена Git. Несколько имён могут принадлежать одному человеку.",
           f"Число участников — {args.members}." if args.members else "Численность не задана. Порог для 8.1 и 8.2 — один, как на сайте без списка группы.",
           "", "## Дубли маркеров", ""]
    out += [f"- {k} — {', '.join(v)}" for k, v in markers.items() if len(v)>1] or ["Не обнаружены."]
    for n, (status, checks) in result.items():
        title = f"{n} {NAMES[n]} — {status}"
        print(title)
        out.extend(["", "## " + title, ""])
        out.extend(f"- [{'x' if ok else ' '}] {note}" for ok, note in checks)
    path = ROOT / "results" / ("checklist-head.md" if args.head else "checklist.md")
    path.parent.mkdir(exist_ok=True)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(summary, path, sep="\n")
    return int(args.strict and (counts["Частично"] + counts["Не прошёл"]) > 0)


if __name__ == "__main__":
    raise SystemExit(main())
