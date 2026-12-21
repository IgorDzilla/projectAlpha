"""Рисунки раздела 2 по уже проверенным данным transport-cli."""
from math import log2

from plot_toro_comparison import plt, save_plot, save_table
from transport_series import CLASSIC, TVD, COMPOSITE, SINE, read_csv

GROUPS = (("Классические схемы", CLASSIC), ("TVD", TVD))
LABEL = dict(zip(CLASSIC + TVD, ("Против потока", "Лакс — Фридрихс", "Лакс — Вендрофф",
                                "Бим — Уорминг", "Minmod", "Van Leer", "Superbee", "MC")))
COLORS = ("#006CA8", "#D04A10", "#008363", "#793AAF")
STYLES = ("-", "--", "-", (0, (4, 2, 1, 2)))


def panel(ax, title, xlabel, ylabel):
    ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=9)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(alpha=.22)
    ax.spines[["top", "right"]].set_visible(False)


def profiles(out, raw, n):
    fig, axes = plt.subplots(2, 2, figsize=(13, 8), sharey=True, layout="constrained",
                             gridspec_kw={"width_ratios": (1.7, 1)})
    fig.suptitle(f"Профиль через пять периодов   ·   N = {n}   ·   CFL = 0,5", weight="bold", fontsize=16)
    for (name, schemes), (full, zoom) in zip(GROUPS, axes):
        panel(full, name, "x", "Среднее u")
        panel(zoom, "Левый фронт ступеньки", "x", "")
        full.set_xlim(0, 1)
        full.axvspan(.03, .17, color="#8295A8", alpha=.13)
        zoom.set_xlim(.03, .17)
        for k, scheme in enumerate(schemes):
            rows = read_csv(raw / scheme / "composite" / str(n) / "solution.csv")[-n:]
            for ax in (full, zoom):
                if k == 0:
                    ax.stairs([r["u_exact"] for r in rows], [i/n for i in range(n+1)],
                              baseline=None, label="Точное", color="#202A35", lw=1.6)
                ax.plot([r["x"] for r in rows], [r["u"] for r in rows], label=LABEL[scheme],
                        color=COLORS[k], ls=STYLES[k], lw=1.8, marker="." if ax is zoom else None)
        full.legend(loc="upper center", bbox_to_anchor=(.5, -.18), frameon=False, ncol=3, fontsize=9)
    save_plot(fig, out / f"profiles_N{n}.png")


def orders(out, rows):
    fig, axes = plt.subplots(1, 2, figsize=(13, 6), sharey=True, layout="constrained")
    fig.suptitle("Сходимость на синусоиде   ·   t = 1   ·   CFL = 0,5", weight="bold", fontsize=16)
    values = {(r["scheme"], r["N"]): r for r in rows if r["test"] == "lin_sine"}
    table = []
    for (name, schemes), ax in zip(GROUPS, axes):
        panel(ax, name, "Число ячеек N", "Ошибка L₁")
        for power, scale, label in ((1, .14, "N⁻¹"), (2, .008, "N⁻²")):
            ax.loglog(SINE, [scale*(20/n)**power for n in SINE], lw=1.2, ls=":",
                      color="#697587", label=label)
        for k, scheme in enumerate(schemes):
            errors = [values[scheme, n]["L1"] for n in SINE]
            for j, n in enumerate(SINE):
                p = log2(errors[j-1]/errors[j]) if j else ""
                table.append(dict(scheme=scheme, N=n, L1=errors[j], Linf=values[scheme, n]["Linf"], p=p))
            ax.loglog(SINE, errors, label=f"{LABEL[scheme]}   p = {p:.3f}", marker="osDx"[k],
                      markersize=8 if k == 2 else 6, markerfacecolor="white", markeredgewidth=1.6,
                      lw=1.8, color=COLORS[k], ls=STYLES[k])
        ax.set_xticks(SINE, labels=SINE)
        ax.minorticks_off()
        ax.legend(loc="upper center", bbox_to_anchor=(.5, -.15), ncol=2,
                  frameon=False, fontsize=9, title="Порядок на сетках 160 и 320")
    save_table(out / "orders.csv", table)
    save_plot(fig, out / "order.png")


def variation(out, raw):
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), layout="constrained")
    fig.suptitle("Полная вариация   ·   маркер и номер шага показывают максимум ΔTV",
                 weight="bold", fontsize=15)
    for n, pair in zip(COMPOSITE, axes):
        for (name, schemes), ax in zip(GROUPS, pair):
            panel(ax, f"{name}   ·   N = {n}", "Время t", "TV")
            for k, scheme in enumerate(schemes):
                samples = read_csv(raw / scheme / "composite" / str(n) / "history.csv")
                peak = max(samples[1:], key=lambda s: s["tv_growth"])
                if k == 0:
                    ax.axhline(samples[0]["tv"], ls=":", lw=1.3, color="#424C59", label="Начальная TV")
                ax.plot([s["time"] for s in samples], [s["tv"] for s in samples],
                        color=COLORS[k], ls=STYLES[k], lw=1.7,
                        label=f'{LABEL[scheme]} · {int(peak["step"])}')
                ax.scatter(peak["time"], peak["tv"], color=COLORS[k], marker="osDx"[k],
                           s=75 if k == 2 else 32, zorder=4)
            ax.legend(loc="upper center", bbox_to_anchor=(.5, -.18), frameon=False, ncol=3, fontsize=9)
    save_plot(fig, out / "tv.png")


def render(out, raw, rows):
    for n in COMPOSITE:
        profiles(out, raw, n)
    orders(out, rows)
    variation(out, raw)
