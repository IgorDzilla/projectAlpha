"""Пять тестов Торо при N=200 и CFL=0.45. Запуск из корня проекта."""
import argparse
import csv
import subprocess
from pathlib import Path
import tomllib

from plot_toro import LABELS, TITLES, PdfPages, plt, read_case

SCHEMES = (
    ("godunov", "Годунов", "#2876af", "--"),
    ("godunov_kolgan", "Годунов — Колган", "#c45722", "-."),
    ("godunov_kolgan_rodionov", "ГКР", "#00856e", "-"),
)
FIELDS = ("density", "velocity", "pressure", "internal_energy")


def grid_config(problem, scheme):
    domain, initial = problem["domain"], problem["initials"]
    text = f"""config_version = 4
[problem]
type = "euler_1d"
[parameters]
gamma = {problem["parameters"]["gamma"]}
[domain]
x = {domain["x"]}
t = {domain["t"]}
[grid]
cells = 200
[initials]
type = "riemann"
discontinuity = {initial["discontinuity"]}
"""
    for side in ("left", "right"):
        text += f"\n[initials.{side}]\n"
        for key, value in initial[side].items():
            text += f"{key} = {value}\n"
        text += f'\n[boundaries.{side}]\ntype = "transmissive"\n'
    text += f'\n[solver]\nmethod = "finite_volume"\nscheme = "{scheme}"\ncfl = 0.45\n'
    if "exact" in problem["solver"]:
        text += "\n[solver.exact]\n"
        for key, value in problem["solver"]["exact"].items():
            text += f"{key} = {value}\n"
    return text


def draw(index, reference, runs):
    fig, axes = plt.subplots(2, 2, figsize=(11.7, 8.3), sharex=True)
    fig.subplots_adjust(top=.79, bottom=.09, left=.085, right=.97, wspace=.23, hspace=.30)
    fig.suptitle(f"Торо {index}. {TITLES[index]}", y=.96, fontsize=20, weight="bold")
    fig.text(.5, .90, f"200 ячеек   ·   CFL = 0,45   ·   t = {reference.times[-1]:g}".replace(".", ","),
             ha="center", fontsize=12)
    for field, ax in zip(FIELDS, axes.flat):
        ax.plot(reference.x, reference.values[field][-1], color="#242932",
                lw=1.3, label="Точное решение", zorder=4)
        for (_, label, color, style), case in zip(SCHEMES, runs):
            ax.plot(case.x, case.values[field][-1], color=color, ls=style, lw=1.6,
                    label=label)
        ax.set_title(LABELS[field], loc="left", fontsize=12)
        ax.set_xlim(0, 1)
        ax.grid(color="#e3e6e8", lw=.7)
        ax.spines[["right", "top"]].set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("x")
    fig.legend(*axes.flat[0].get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(.5, .875), ncol=4, frameon=False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path("build"))
    parser.add_argument("--output", type=Path, default=Path("results/toro-comparison"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    subprocess.run([args.build / "riemann-test"], check=True)
    fields = ("scheme", "cells", "cfl", "final_time", "epsilon_n", "tv_numerical",
              "tv_exact", "tv_plus", "replacements", "status")
    with (args.output / "density_metrics.csv").open("w", newline="") as out, \
            PdfPages(args.output / "toro-comparison.pdf") as pdf:
        summary = csv.DictWriter(out, fieldnames=("test", *fields))
        summary.writeheader()
        for index in range(1, 6):
            name = f"toro_{index}"
            directory = args.output / name
            directory.mkdir()
            source = tomllib.loads((Path("configs") / f"{name}.toml").read_text())
            reference_dir = args.build / "toro-results" / name
            reference = read_case(reference_dir)
            (directory / "exact.csv").write_bytes((reference_dir / "profile.csv").read_bytes())
            runs = []
            for scheme, *_ in SCHEMES:
                config = directory / f"{scheme}.toml"
                config.write_text(grid_config(source, scheme))
                run_dir = directory / scheme
                subprocess.run([args.build / "solver-cli", config, "--output-dir", run_dir], check=True)
                case = read_case(run_dir)
                if case.times[-1] != reference.times[-1] or case.meta["scheme"] != scheme:
                    raise ValueError(f"Несогласованные результаты: {name}, {scheme}")
                summary.writerow({"test": index, **{key: case.meta[key] for key in fields}})
                runs.append(case)
            fig = draw(index, reference, runs)
            fig.savefig(directory / "profiles.png", dpi=165)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
