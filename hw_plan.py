"""Сетки, варианты, имена файлов и общие расчёты разделов 6 и 7."""
from dataclasses import dataclass

import zachet_table as z

HW = z.ROOT / "results/hw"
REPORTS = {"eno3": "7.1", "weno5": "7.2", "semenov": "7.3", "maccormack": "7.4"}
TORO = tuple(t for t in z.RIEMANN if t != "sod")
GAS = (*z.RIEMANN, "smooth")
SWEEP = z.SIZES["sod"]
LINEAR = (20, 40, 80, 160, 320)
RECON = (32, 64, 128, 256)
END = {"smooth": 1., "lin_sine": 1., "adv_step": 5., "adv_sin2": 5., "hopf": .4, "recon_sin": 0.,
       **{test: case[1] for test, case in z.RIEMANN.items()}}
# Имена рисунков совпадают с \plot в hw/*.tex.
FIGURES = {
    "eno3": ("toro1", "toro2", "toro3", "toro4", "toro5", "variables", "sod", "cost"),
    "weno5": ("toro1", "toro2", "toro3", "toro4", "toro5", "cost"),
    "semenov": ("transport", "passes", "cost"),
    "maccormack": ("sod", "toro1", "toro2", "toro3", "toro4", "toro5", "cost", "diagnostics"),
}
# Сравнение «ошибка — время»: схемы и задачи из условий ДЗ.
COST = {
    "eno3": (("eno3", "gkr"), ("smooth", "sod")),
    "weno5": (("weno5", "eno3"), ("smooth", *TORO)),
    "semenov": (("semenov", "gk", "gkr"), ("sod", *TORO)),
    "maccormack": (("maccormack", "gkr"), ("smooth", "sod", "toro3")),
}


@dataclass(frozen=True)
class Run:
    hw: str
    scheme: str
    flux: str
    test: str
    N: int
    CFL: float
    t_end: float
    # Дополнительные параметры [solver].
    options: tuple = ()
    # False — вариант, который ключ таблицы не отличает от основного. Хранится в extra.csv.
    table: bool = True
    # Отказ — ожидаемый результат опыта. Сохраняется в extra.csv вместо остановки серии.
    may_fail: bool = False

    @property
    def key(self):
        return self.scheme, self.flux, self.test, self.N, self.CFL, self.t_end


def gas(hw, scheme, test, n, *, cfl=None, **kw):
    base = scheme.removesuffix("_k0")
    return Run(hw, scheme, z.CATALOG[base].flux, test, n,
               z.case_cfl(base, test, n) if cfl is None else cfl, END[test], **kw)


def plain(hw, scheme, test, n, cfl, **kw):
    return Run(hw, scheme, "none", test, n, cfl, END[test], **kw)


def registry():
    for scheme in ("eno3", "weno5"):
        for n in z.SIZES["smooth"]:
            yield gas(scheme, scheme, "smooth", n)
        for test in TORO:
            for n in SWEEP:
                yield gas(scheme, scheme, test, n)
    yield gas("eno3", "eno3", "sod", 200)
    for test in ("toro3", "toro4"):
        yield gas("eno3", "eno3", test, 100, options=(("reconstruction_variables", "conservative"),),
                  table=False)
    for n in z.SIZES["smooth"]:
        yield gas("weno5", "weno5", "smooth", n, cfl=.4, table=False)

    for variant in ("lin_godunov", "lin_minmod", "semenov_s0", "semenov_mm", "semenov_sim"):
        for n in RECON:
            yield plain("semenov", variant, "recon_sin", n, 0.)
    for n in RECON:
        yield plain("semenov", "recon3", "recon_sin", n, 0., table=False)
    for variant in ("lin_godunov", "lin_minmod", "semenov_s0", "semenov_mm",
                    "semenov_sim", "lin_vanleer", "semenov_vl"):
        for n in (100, 400):
            for test in ("adv_step", "adv_sin2"):
                yield plain("semenov", variant, test, n, .5)
    for test in ("sod", *TORO):
        for n in (100, 200):
            yield gas("semenov", "semenov", test, n)

    for test in ("lin_sine", "hopf"):
        for n in LINEAR:
            yield plain("maccormack", "maccormack", test, n, .8)
        yield plain("maccormack", "upwind", test, 320, .8, table=False)
    for n in SWEEP:
        yield gas("maccormack", "maccormack", "sod", n)
        yield gas("maccormack", "maccormack_k0", "sod", n, options=(("kappa", 0),))
    for kappa in (.5, 2):
        yield gas("maccormack", "maccormack", "sod", 200, options=(("kappa", kappa),), table=False)
    # Основной CFL из задания и дополнительные опыты с чередованием из §23.20.
    for cfl in (.8, .6, .7):
        yield gas("maccormack", "maccormack_k0", "sod", 200, cfl=cfl,
                  options=(("kappa", 0), ("alternate", True)), table=False, may_fail=True)
    for test in TORO:
        yield gas("maccormack", "maccormack", test, 200)
    # Поиск наибольшего C без отрицательного давления на Торо-2. Основная строка — C = 0,2.
    for cfl in (.201723, .201724, .21, .22, .23, .24, .25, .3, .4, .6, .8):
        yield gas("maccormack", "maccormack", "toro2", 200, cfl=cfl, table=False, may_fail=True)


def shared():
    """Строки, которые уже создаёт make run для раздела 6."""
    return {(s, f, t, n, c, END[t]) for s, _, t, n, c, f in z.comparison_series(z.CATALOG)}


def literal(value):
    if isinstance(value, bool):
        return str(value).lower()
    return f'"{value}"' if isinstance(value, str) else str(value)


def extras(run):
    return ";".join(f"{k}={literal(v)}" for k, v in run.options)


def hw_folder(run):
    return case_folder(run.hw, run.scheme, run.test, run.N, run.CFL, run.options)


def case_folder(hw, scheme, test, n, cfl, options):
    tail = ";".join(f"{k}={literal(v)}" for k, v in options) or "main"
    return z.RAW / "hw" / hw / scheme / test / str(n) / f"cfl={cfl:g}" / tail
