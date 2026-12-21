"""Поля каверны, осевые профили и сравнение с точками из графиков §23.18."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import numpy as np


def load(path, meta):
    shape = int(meta["ny"]), int(meta["nx"])
    data = np.genfromtxt(path, delimiter=",", names=True).reshape(shape)
    return data["x"][0], data["y"][:, 0], data


def centerline(field):
    """Интерполяция на центральную вертикаль, включая сетки с чётным числом узлов."""
    n = field.shape[1]
    return (field[:, n // 2] + field[:, (n-1) // 2]) / 2


def vortex_center(x, y, data, lid):
    """Ближайший узел экстремума массовой функции тока с уточнением нуля скорости."""
    if not lid:
        return None, None
    u, v = data["u"], data["v"]
    flux = data["density"] * u
    psi = np.zeros_like(flux)
    psi[1:] = np.cumsum((flux[:-1] + flux[1:]) * np.diff(y)[:, None] / 2, axis=0)
    j, i = np.unravel_index(np.argmin(np.sign(lid)*psi), psi.shape)
    if i in (0, len(x)-1) or j in (0, len(y)-1):
        return None, None
    jac = np.array([[(w[j, i+1] - w[j, i-1]) / 2, (w[j+1, i] - w[j-1, i]) / 2]
                    for w in (u, v)])
    if np.linalg.det(jac) <= 0:
        return None, None
    dx, dy = np.linalg.solve(jac, [-u[j, i], -v[j, i]])
    if max(abs(dx), abs(dy)) > 2:
        return None, None
    return x[i]+dx*(x[1]-x[0]), y[j]+dy*(y[1]-y[0])


def profiles(folder, axes, x, y, data, re, lid):
    reference = Path(__file__).parent / "scripts/cavity_reference.csv"
    with reference.open() as stream:
        points = list(csv.DictReader(stream))
    errors = []
    with (folder / "profiles.csv").open("w") as stream:
        table = csv.writer(stream)
        table.writerow(["component", "coordinate", "velocity"])
        for ax, name, coord, field, title in zip(
                axes, ("u", "v"), (y, x), (data["u"], data["v"].T),
                ("u при x = 0,5", "v при y = 0,5")):
            values = centerline(field)
            table.writerows((name, p, a) for p, a in zip(coord, values))
            ax.plot(coord, values, color="#006e70", lw=2, label="Мак-Кормак")
            pts = [(float(row["coordinate"]), float(row["value"])) for row in points
                   if float(row["Re"]) == re and row["component"] == name]
            if pts and lid > 0:
                pos, target = np.array(pts).T
                error = np.max(np.abs(np.interp(pos, coord, values)/lid-target))
                errors.append(error)
                ax.scatter(pos, lid*target, color="#b65324", edgecolors="white", s=32,
                           zorder=3, label=f"Ghia (§23)   Δmax ≈ {error:.4f}")
            else:
                errors.append(None)
            ax.set(title=title, xlabel="y" if name == "u" else "x", ylabel=name, xlim=(0, 1))
            ax.legend(frameon=False, fontsize=9)
    return errors


def animate(folder, meta, vmax):
    frames = sorted(folder.glob("step_*.csv"), key=lambda p: int(p.stem.split("_")[1]))
    if not frames:
        raise ValueError("Для анимации задайте save_every > 0 и сохраните несколько слоёв")
    frames.append(folder / "solution.csv")
    fig, ax = plt.subplots(figsize=(6, 5), layout="constrained")
    image = ax.imshow(np.zeros((int(meta["ny"]), int(meta["nx"]))), extent=(0, 1, 0, 1),
                      origin="lower", cmap="magma", vmin=0, vmax=vmax)
    fig.colorbar(image, ax=ax, label="Модуль скорости")
    ax.set(xlabel="x", ylabel="y")

    def draw(path):
        _, _, data = load(path, meta)
        image.set_data(np.hypot(data["u"], data["v"]))
        ax.set_title(f"Re = {meta['reynolds']}     t = {data['time'][0, 0]:.3f}")

    clip = FuncAnimation(fig, draw, frames=frames, repeat=False)
    clip.save(folder / "flow.gif", writer=PillowWriter(fps=8))
    plt.close(fig)


def render(folder, movie=False):
    meta = dict(line.split("=", 1) for line in (folder / "run.txt").read_text().splitlines())
    if meta.get("status") != "complete":
        raise ValueError(f"{folder}: расчёт не завершён")
    x, y, data = load(folder / "solution.csv", meta)
    re, lid = float(meta["reynolds"]), float(meta["lid_velocity"])
    u, v = data["u"], data["v"]
    speed = np.hypot(u, v)
    omega = np.gradient(v, x, axis=1, edge_order=2) - np.gradient(u, y, axis=0, edge_order=2)
    history = np.genfromtxt(folder / "history.csv", delimiter=",", names=True)
    label = "установление" if meta["stop"] == "steady" else "конечное время"
    caption = (f"Каверна    /    Re = {re:g}     Ma = {float(meta['mach']):g}     "
               f"{len(x)} × {len(y)}     t = {float(meta['final_time']):.3f}    ·    {label}")
    fig, axes = plt.subplots(2, 3, figsize=(14, 9), layout="constrained")
    fig.suptitle(caption, fontsize=17, color="#173451")
    vectors, flow, spin, density, pressure, rate = axes.flat
    limit = max(np.percentile(np.abs(omega), 97), 1e-12)
    for ax, field, title, cmap, options in [
            (vectors, speed, "Скорость", "viridis", {}),
            (spin, omega, "Завихренность", "RdBu_r", dict(vmin=-limit, vmax=limit)),
            (density, data["density"], "Плотность", "cividis", {}),
            (pressure, data["pressure"], "Давление", "inferno", {})]:
        # Углы крышки дают локальные экстремумы. Границы шкалы помечаем стрелками.
        if ax in (density, pressure):
            low, high = np.percentile(field, [1, 99])
            if high > low:
                options = dict(vmin=low, vmax=high)
        image = ax.pcolormesh(x, y, field, shading="gouraud", cmap=cmap, **options)
        fig.colorbar(image, ax=ax, orientation="horizontal", pad=.06, shrink=.8,
                     extend="both" if options else "neither")
        ax.set(title=title, aspect="equal")
    ix, iy = slice(None, None, max(1, len(x)//18)), slice(None, None, max(1, len(y)//18))
    vectors.quiver(x[ix], y[iy], u[iy, ix], v[iy, ix], color="white",
                   scale=max(1e-12, speed.max())*10, width=.003)
    flow.streamplot(x, y, u, v, density=1.5, linewidth=.9, color="#006e70", arrowsize=.9)
    xc, yc = vortex_center(x, y, data, lid)
    if xc is not None:
        flow.scatter(xc, yc, marker="+", color="#b65324", linewidth=2, s=90, zorder=4)
    flow.set(title="Линии тока", aspect="equal", xlim=(0, 1), ylim=(0, 1))
    good = np.isfinite(history["residual"])
    if good.any():
        rate.semilogy(history["time"][good], np.maximum(history["residual"][good], 1e-16),
                      color="#006e70", marker=".", lw=1.6)
        if float(meta["tolerance"]) > 0:
            rate.axhline(float(meta["tolerance"]), color="#b65324", ls="--", label="Допуск")
            rate.legend(frameon=False)
    else:
        rate.text(.5, .5, "Нет полного интервала сравнения", ha="center", transform=rate.transAxes)
    rate.set(title="Изменение скорости за единицу времени", xlabel="t", box_aspect=1)
    rate.grid(alpha=.2)
    fig.savefig(folder / "fields.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    fig.suptitle(caption, color="#173451")
    for ax in axes:
        ax.grid(alpha=.2)
    eu, ev = profiles(folder, axes, x, y, data, re, lid)
    fig.savefig(folder / "profiles.png", dpi=150)
    plt.close(fig)
    if movie:
        animate(folder, meta, max(1e-12, speed.max()))
    return dict(Re=re, nx=len(x), ny=len(y), stop=meta["stop"], time=meta["final_time"],
                steps=meta["accepted_steps"], mass_change=history["mass"][-1]/history["mass"][0]-1,
                residual=history["residual"][good][-1] if good.any() else None,
                u_error=eu, v_error=ev, vortex_x=xc, vortex_y=yc)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--animate", action="store_true")
    args = parser.parse_args()
    folders = [args.folder] if (args.folder/"run.txt").exists() else sorted(
        p.parent for p in args.folder.glob("*/run.txt"))
    if not folders:
        parser.error("Не найден run.txt")
    rows = [render(folder, args.animate) for folder in folders]
    with (args.folder / "summary.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda row: (row["Re"], row["nx"])))
