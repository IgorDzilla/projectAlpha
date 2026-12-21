"""Зачётный раздел 2. Формирование запусков и проверка результатов без Matplotlib."""
import csv
import math
import tomllib
import timing

CLASSIC = ("upwind", "lax_friedrichs", "lax_wendroff", "beam_warming")
TVD = ("tvd_minmod", "tvd_vanleer", "tvd_superbee", "tvd_mc")
SCHEMES = CLASSIC + TVD
SINE = (20, 40, 80, 160, 320)
COMPOSITE = (100, 400)
CFL = .5
END = {"sine": 1., "composite": 5.}
TESTS = {"sine": ("lin_sine",), "composite": ("adv_step", "adv_sin2")}


def series():
    for scheme in SCHEMES:
        for profile, sizes in (("sine", SINE), ("composite", COMPOSITE)):
            for n in sizes:
                yield scheme, profile, n


def config_text(scheme, profile, n):
    method = f'scheme = "{scheme}"'
    if scheme in TVD:
        method = f'scheme = "tvd"\nlimiter = "{scheme.removeprefix("tvd_")}"'
    return f"""config_version = 1
[problem]
type = "linear_transport_1d"
[parameters]
speed = 1.0
[domain]
x = [0.0, 1.0]
t = [0.0, {END[profile]}]
[grid]
cells = {n}
[initials]
type = "{profile}"
[boundaries]
type = "periodic"
[solver]
{method}
cfl = {CFL}
"""


def read_csv(path):
    with path.open() as stream:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]


def check_history(folder, meta, n, steps, mass):
    samples = read_csv(folder / "history.csv")
    if len(samples) != steps+1:
        raise ValueError(f"{folder}: неполная история")
    for i, sample in enumerate(samples):
        delta = sample["tv"]-samples[i-1]["tv"] if i else 0
        if (not all(map(math.isfinite, sample.values())) or sample["step"] != i
                or abs(sample["time"] - i*CFL/n) > 1e-12
                or abs(sample["mass"] - mass) > 1e-11 or sample["tv_growth"] != delta):
            raise ValueError(f"{folder}: неверная история на шаге {i}")
        if meta["scheme"] in TVD and delta > 1e-10:
            raise ValueError(f"{folder}: рост TV на шаге {i} на {delta}")
    peak = max(samples[1:], key=lambda s: s["tv_growth"])
    if (peak["tv_growth"] != float(meta["TV_growth"]) or peak["step"] != int(meta["tv_max_step"])
            or samples[0]["mass"] != float(meta["initial_mass"])
            or samples[-1]["mass"] != float(meta["final_mass"])):
        raise ValueError(f"{folder}: история расходится с run.txt")
    return samples


def norms(rows, n):
    return math.fsum(r["error"] for r in rows)/n, max(r["error"] for r in rows)


def check_solution(folder, meta, n, end, samples):
    rows = read_csv(folder / "solution.csv")
    if len(rows) != 2*n:
        raise ValueError(f"{folder}: неполные слои")
    for i, r in enumerate(rows):
        if (not all(map(math.isfinite, r.values())) or r["time"] != (0 if i < n else end)
                or r["cell"] != i % n or abs(r["x"] - (i % n + .5)/n) > 1e-14
                or r["error"] != abs(r["u"]-r["u_exact"]) or (i < n and r["error"] != 0)
                or r["u_exact"] != rows[i % n]["u_exact"]):
            raise ValueError(f"{folder}: неверное решение в строке {i+2}")
    for layer, sample in ((rows[:n], samples[0]), (rows[n:], samples[-1])):
        tv = math.fsum(abs(r["u"]-layer[j-1]["u"]) for j, r in enumerate(layer))
        mass = math.fsum(r["u"] for r in layer)/n
        if abs(tv-sample["tv"]) > 1e-11 or abs(mass-sample["mass"]) > 1e-11:
            raise ValueError(f"{folder}: решение расходится с историей")
    l1, linf = norms(rows[n:], n)
    if not math.isclose(l1, float(meta["L1"]), rel_tol=1e-12) or linf != float(meta["Linf"]):
        raise ValueError(f"{folder}: ошибки расходятся с run.txt")
    return rows[n:]


def collect(raw, machine=None):
    if (raw / ".incomplete").exists():
        raise ValueError("Серия переноса прервана. Повторите make transport")
    for scheme, profile, n in series():
        folder = raw / scheme / profile / str(n)
        if tomllib.loads(folder.with_suffix(".toml").read_text()) != tomllib.loads(config_text(scheme, profile, n)):
            raise ValueError(f"{folder}: изменились параметры расчёта")
        meta = dict(line.split("=", 1) for line in (folder / "run.txt").read_text().splitlines())
        timing.check_case(meta, folder, machine)
        end = END[profile]
        steps = int(n*end/CFL)
        cpu = float(meta["integration_seconds"])
        if (meta["status"] != "complete" or meta["scheme"] != scheme or meta["profile"] != profile
                or int(meta["cells"]) != n or float(meta["cfl"]) != CFL or float(meta["speed"]) != 1
                or float(meta["initial_time"]) != 0 or float(meta["final_time"]) != end
                or int(meta["accepted_steps"]) != steps or not 0 < cpu < math.inf):
            raise ValueError(f"{folder}: неверные параметры запуска")
        samples = check_history(folder, meta, n, steps, 0 if profile == "sine" else .45)
        final = check_solution(folder, meta, n, end, samples)
        for test in TESTS[profile]:
            region = final
            if test == "adv_step":
                region = [r for r in final if r["x"] < .4]
            elif test == "adv_sin2":
                region = [r for r in final if r["x"] > .4]
            l1, linf = norms(region, n)
            yield dict(scheme=scheme, flux="none", test=test, N=n, CFL=CFL, t_end=end,
                       L1=l1, Linf=linf, cpu_s=cpu, steps=steps, TV_growth=float(meta["TV_growth"]))


def check(rows):
    for scheme, profile, n in series():
        for test in TESTS[profile]:
            r = rows.get((scheme, "none", test, n, CFL, END[profile]))
            if not r or int(r["steps"]) != int(n*END[profile]/CFL):
                raise ValueError(f"Пропущен или неверен расчёт {scheme} {test} N={n}")
            growth = float(r["TV_growth"])
            if scheme in TVD and growth > 1e-10:
                raise ValueError(f"{scheme} {test} N={n}: рост TV {growth}")
            if scheme == "lax_wendroff" and test == "adv_step" and n == 100 and growth < 1e-3:
                raise ValueError("Не обнаружен ожидаемый рост TV Лакса — Вендроффа")
            if test == "adv_sin2":
                other = rows[scheme, "none", "adv_step", n, CFL, END[profile]]
                if any(float(r[k]) != float(other[k]) for k in ("cpu_s", "steps", "TV_growth")):
                    raise ValueError(f"{scheme} N={n}: участки относятся к разным запускам")
    for scheme in SCHEMES:
        errors = [float(rows[scheme, "none", "lin_sine", n, CFL, 1.]["L1"]) for n in SINE]
        if min(errors) <= 0:
            raise ValueError(f"{scheme}: порядок не определён")
        order = math.log2(errors[-2]/errors[-1])
        print(f"{scheme} lin_sine N=160,320: p={order:.4f}")
        if scheme in CLASSIC and order < (.85 if scheme in CLASSIC[:2] else 1.85):
            raise ValueError(f"{scheme}: порядок ниже порога")
