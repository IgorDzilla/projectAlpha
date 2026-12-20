import argparse
import copy
import csv
import hashlib
import json
import os
import math
import re
import statistics
import subprocess
from pathlib import Path

import numpy as np
from plot_toro_comparison import config_text, SCHEMES, SCHEME_NAMES, plt, FIELDS, LABELS
from benchmark_part5 import read_problem


ROOT = Path(__file__).resolve().parent
ALL_FIELDS = (*FIELDS, "entropy")
SHORT_NAMES = dict(zip(SCHEMES, ("G", "GK", "GKR")))


def save_table(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def load_profile(folder):
    data = np.genfromtxt(folder / "solution.csv", names=True, delimiter=",")
    data = np.atleast_1d(data)
    times = np.unique(data["time"])
    cells = int(np.sum(data["time"] == times[0]))
    values = {name: data[name].reshape(-1, cells) for name in data.dtype.names if name not in ("time", "cell", "x")}
    values["internal_energy"] = values["pressure"] / (0.4 * values["density"])
    values["entropy"] = values["pressure"] / values["density"] ** 1.4
    return data["x"][:cells], times, values


def metadata(folder):
    path = folder / "run.txt"
    if not path.exists():
        return {}
    return dict(line.split("=", 1) for line in path.read_text().splitlines() if "=" in line)


def execute(cli, output, name, problem, scheme, cells, cfl, scale=1, history=True, hypothesis=""):
    case = output / "cases" / name
    config = config_text(problem, cells, scheme, cfl)
    request = {"config": config, "slope_scale": scale, "history": history,
               "executable_sha256": hashlib.sha256(cli.read_bytes()).hexdigest(), "hypothesis": hypothesis}
    request_path = output / "inputs" / f"{name}.json"
    if (case / "stdout.txt").exists():
        if json.loads(request_path.read_text(encoding="utf-8")) != request:
            raise RuntimeError(f"Changed input or executable for {name}; use a new output directory")
        return case
    request_path.write_text(json.dumps(request, ensure_ascii=False, indent=2), encoding="utf-8")
    config_path = output / "inputs" / f"{name}.toml"
    config_path.write_text(config, encoding="utf-8")
    command = [str(cli), str(config_path), "--output-dir", str(case), "--slope-scale", str(scale)]
    if history:
        command.append("--history")
    result = subprocess.run(command, capture_output=True, text=True)
    case.mkdir(parents=True, exist_ok=True)
    (case / "stdout.txt").write_text(result.stdout, encoding="utf-8")
    (case / "stderr.txt").write_text(result.stderr, encoding="utf-8")
    (case / "exit_code.txt").write_text(str(result.returncode))
    return case


def exact_case(cli, output, problem):
    config = config_text(problem, 16000)
    key = hashlib.sha256(config.encode()).hexdigest()[:16]
    folder = output / "exact" / key
    if not (folder / "run.txt").exists():
        path = output / "inputs" / f"exact_{key}.toml"
        path.write_text(config, encoding="utf-8")
        result = subprocess.run([str(cli), str(path), "--output-dir", str(folder)], capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr)
    return folder


def time_case(cli, output, name, scale):
    times = []
    path = output / "inputs" / f"{name}.toml"
    for repeat in range(4):
        result = subprocess.run([str(cli), str(path), "--slope-scale", str(scale)], capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr)
        seconds = float(re.search(r"integration_seconds=([^\r\n]+)", result.stdout)[1])
        if repeat:
            times.append(seconds)
    return {"median_seconds": statistics.median(times), "min_seconds": min(times), "max_seconds": max(times)}


def window_metrics(x, values, mask, reference, prefix, fields=ALL_FIELDS):
    row = {prefix + "cells": int(mask.sum())}
    if mask.sum() < 3:
        return row
    for field in fields:
        y = values[field][-1][mask]
        target = reference[field]
        delta = np.diff(y)
        tolerance = max(1e-12, 1e-6 * max(abs(target), np.max(abs(y))))
        significant = delta[np.abs(delta) > tolerance]
        extrema = int(np.sum(significant[:-1] * significant[1:] < 0))
        excess = float(np.abs(delta).sum() - abs(y[-1] - y[0]))
        peaks = np.flatnonzero((delta[:-1] > tolerance) & (delta[1:] < -tolerance)) + 1
        spacing = float(np.median(np.diff(peaks))) if len(peaks) >= 2 else ""
        row.update({prefix + field + "_amplitude": float(np.max(abs(y-target))),
                    prefix + field + "_excess_tv": max(0, excess),
                    prefix + field + "_extrema": extrema,
                    prefix + field + "_peak_spacing_cells": spacing})
        if field=="entropy":
            row[prefix+"entropy_min"]=float(np.min(y))
            row[prefix+"entropy_max"]=float(np.max(y))
    return row


def analyze_case(cli, output, entry, folder):
    meta = metadata(folder)
    row = {key: entry[key] for key in ("name", "test", "scheme", "cells", "cfl", "scale", "control", "hypothesis")}
    exit_code = int((folder / "exit_code.txt").read_text())
    status = meta.get("status", "input_or_output_error")
    if exit_code and status == "complete":
        status = "process_failed"
    row.update(status=status, final_time=meta.get("final_time", ""),
               epsilon_n=meta.get("epsilon_n", ""), tv_plus=meta.get("tv_plus", ""),
               replacements=meta.get("replacements", ""), accepted_steps=meta.get("accepted_steps", ""))
    if not (folder / "solution.csv").exists():
        return row
    x, times, values = load_profile(folder)
    row.update(last_saved_time=float(times[-1]))
    if entry["test"] == "entropy":
        row.update(max_u_deviation=float(np.max(abs(values["velocity"][-1]-1))),
                   max_p_deviation=float(np.max(abs(values["pressure"][-1]-1))))
        n = len(x)
        exact = 1 + .2 * np.sinc(1/n) * np.sin(2*np.pi*(x-times[-1]))
        local_error = abs(values["density"][-1] - exact)
        extremum_window = (abs(x-.25) < .05) | (abs(x-.75) < .05)
        row["extremum_error_fraction"] = float(local_error[extremum_window].sum()/max(local_error.sum(), 1e-300))
        return row
    problem = copy.deepcopy(entry["problem"])
    problem["domain"]["t"][1] = float(times[-1])
    exact_folder = exact_case(cli, output, problem)
    ref_meta = metadata(exact_folder)
    t = float(times[-1]) - problem["domain"]["t"][0]
    x0 = problem["initials"]["discontinuity"]
    contact = x0 + t*float(ref_meta["contact"])
    dx = (problem["domain"]["x"][1]-problem["domain"]["x"][0])/len(x)
    for side in ("left", "right"):
        tail = x0 + t*float(ref_meta[f"{side}_tail"])
        lo, hi = sorted((tail, contact))
        rho = float(ref_meta[f"rho_star_{side}"])
        p = float(ref_meta["p_star"])
        plateau = {"density": rho, "velocity": float(ref_meta["u_star"]), "pressure": p,
                   "internal_energy": p/(.4*rho), "entropy": p/rho**1.4}
        mask = (x > lo+4*dx) & (x < hi-4*dx)
        row.update(window_metrics(x, values, mask, plateau, side + "_star_"))
        if ref_meta[f"{side}_type"] == "rarefaction":
            head = x0 + t*float(ref_meta[f"{side}_head"])
            a, b = sorted((head, tail))
            fan = (x > a+2*dx) & (x < b-2*dx)
            state = problem["initials"][side]
            s = state["pressure"]/state["density"]**1.4
            row.update(window_metrics(x, values, fan, {"entropy": s}, side + "_fan_", fields=("entropy",)))
    if entry["test"] == 2:
        lo = x0+t*float(ref_meta["left_tail"])
        hi = x0+t*float(ref_meta["right_tail"])
        mask = (x >= lo) & (x <= hi)
        e_star = float(ref_meta["p_star"])/(.4*float(ref_meta["rho_star_left"]))
        energy = values["internal_energy"][-1]
        if mask.any():
            peak = np.flatnonzero(mask)[np.argmax(energy[mask])]
            row.update(peak_e=float(energy[peak]), exact_e=e_star, peak_ratio=float(energy[peak]/e_star),
                       peak_entropy=float(values["entropy"][-1][peak]), peak_x=float(x[peak]),
                       peak_cells=int(np.sum(energy[mask] > 1.1*e_star)),
                       peak_half_height_cells=int(np.sum(energy[mask] > e_star+.5*(energy[peak]-e_star))))
    return row


def plan(cli,output):
    entries = []
    def add(test, scheme, cells=200, cfl=.45, scale=1, control="baseline", history=True, timed=False, change=None, hypothesis=""):
        problem = read_problem("entropy_wave.toml" if test == "entropy" else f"toro_{test}.toml")
        if change:
            change(problem)
        name = f"{test}_{SHORT_NAMES[scheme]}_n{cells}_c{cfl:g}_s{scale:g}_{control}"
        entries.append(dict(name=name, test=test, scheme=scheme, cells=cells, cfl=cfl, scale=scale,
                            control=control, history=history, timed=timed, problem=problem, hypothesis=hypothesis))
    for test in range(1,6):
        for scheme in SCHEMES:
            add(test,scheme,timed=test in (2,5) or scheme==SCHEMES[2])
            add(test,scheme,cells=800,history=False,control="refine",timed=scheme==SCHEMES[2],
                hypothesis="Refinement reduces spatial extent of start-up errors; persistent growing oscillations suggest instability")
    for test in (2,5):
        for scheme in SCHEMES:
            add(test,scheme,cfl=.2,control="lower_cfl",hypothesis="If a CFL instability causes the artifact, reducing CFL should suppress its growth")
            add(test,scheme,control="shift_half_cell",timed=scheme==SCHEMES[2],change=lambda p:p["initials"].update(discontinuity=.5025),
                hypothesis="If initialization relative to cell faces matters, half-cell shift changes the amplitude")
        for scheme in SCHEMES[1:]:
            for scale in (0,.5):
                add(test,scheme,scale=scale,control="reduce_slopes",timed=scale==.5,
                    hypothesis="If reconstruction amplifies the artifact, reducing slopes reduces oscillations; zero slopes reproduce Godunov")
        add(test,SCHEMES[2],control="tight_riemann",change=lambda p:p["solver"].update(exact={"pressure_rtol":1e-10,"max_iterations":100}),
            hypothesis="If nonlinear Riemann tolerance causes the artifact, a tighter tolerance should remove it")
    for speed in (1,.5):
        def change(p, speed=speed):
            p["initials"]["left"]["velocity"]=-speed
            p["initials"]["right"]["velocity"]=speed
        add(2,SCHEMES[2],control=f"expansion_speed_{speed:g}",change=change,
            hypothesis="Expansion-induced entropy production weakens when expansion strength is reduced; this changes the physical problem")
    add(1,SCHEMES[1],cells=1600,control="fine_fan",timed=True)
    for cells in (200,800):
        add(1,SCHEMES[1],cells=cells,cfl=.9,control="high_cfl",hypothesis="Temporal instability grows faster at high CFL and fine resolution")
    for cells in (200,400,800):
        add("entropy",SCHEMES[1],cells=cells,cfl=.9,control="high_cfl",hypothesis="Pressure and velocity perturbations grow even though the entropy-wave scalar Courant number is small")
    add("entropy",SCHEMES[1],cells=400,control="stable_history")
    for scheme in SCHEMES[1:]:
        for scale in (1,.5):
            for cells in (100,200,400,800):
                add("entropy",scheme,cells=cells,scale=scale,history=False,timed=True,control="smooth_cost")
    for test in (1,3,4):
        for scheme in SCHEMES[1:]:
            add(test,scheme,cfl=.2,control="lower_cfl",hypothesis="A temporal artifact should weaken when only the time step is reduced")
            for scale in (0,.5):
                add(test,scheme,scale=scale,control="reduce_slopes",timed=scale==.5,
                    hypothesis="Reducing reconstruction tests whether higher-order slopes amplify the plateau oscillations")
        add(test,SCHEMES[2],control="shift_half_cell",change=lambda p:p["initials"].update(discontinuity=.5025),
            hypothesis="Dependence on initial grid alignment supports an initialization contribution")
    for scale in (0,.5):
        add("entropy",SCHEMES[1],cells=400,cfl=.9,scale=scale,control="high_cfl_reduced_slopes",
            hypothesis="Suppressing the reconstruction should suppress the high-CFL growth")
    for scheme in (SCHEMES[0],SCHEMES[2]):
        add("entropy",scheme,cells=400,cfl=.9,control="high_cfl_other_scheme",
            hypothesis="Changing only the scheme tests whether growth belongs to the GK time discretization")
    add("entropy",SCHEMES[1],cells=400,cfl=.9,control="high_cfl_tight_riemann",
        change=lambda p:p["solver"].update(exact={"pressure_rtol":1e-10,"max_iterations":100}),
        hypothesis="If Riemann tolerance triggers the breakdown, tightening the tolerance should suppress growth")
    add(1,SCHEMES[2],cells=1600,history=False,control="fine_fan",timed=True)
    for test in (1,3,4):
        add(test,SCHEMES[2],control="tight_riemann",change=lambda p:p["solver"].update(exact={"pressure_rtol":1e-10,"max_iterations":100}),
            hypothesis="Riemann iteration errors should change when the tolerance is tightened")
    for test in (1,3,4):
        problem=read_problem(f"toro_{test}.toml")
        reference=metadata(exact_case(cli,output,problem))
        star="right" if test==4 else "left"
        side="left" if test==4 else "right"
        state={"density":float(reference[f"rho_star_{star}"]),"velocity":float(reference["u_star"]),"pressure":float(reference["p_star"])}
        for scheme in SCHEMES:
            add(test,scheme,control="isolated_rarefaction",change=lambda p,side=side,state=state:p["initials"].update({side:state}),
                hypothesis="If the tail deviation originates in rarefaction discretization, it persists when the other wave families are removed")
    return entries


def plot_profiles(cli, output, entries):
    for test in range(1,6):
        base = [entry for entry in entries if entry["test"]==test and entry["control"]=="baseline"]
        exact_folder = exact_case(cli,output,base[0]["problem"])
        rx, rt, reference = load_profile(exact_folder)
        fig, axes = plt.subplots(3,2,figsize=(11,9),layout="constrained")
        for field, ax in zip(ALL_FIELDS,axes.flat):
            ax.plot(rx,reference[field][-1],"k--",lw=1,label="Точное")
            for entry in base:
                x,t,values=load_profile(output/"cases"/entry["name"])
                ax.plot(x,values[field][-1],label=SHORT_NAMES[entry["scheme"]])
            ax.set(title=LABELS[field],xlabel="x")
            ax.grid(alpha=.25)
        axes.flat[-1].axis("off")
        axes.flat[-1].legend(*axes.flat[0].get_legend_handles_labels(),loc="center")
        fig.suptitle(f"Торо {test}, N=200, CFL=0.45")
        fig.savefig(output/f"toro_{test}_survey.png",dpi=140)
        plt.close(fig)
    for test in (2,5):
        chosen = [entry for entry in entries if entry["test"]==test and entry["scheme"]==SCHEMES[2]
                  and entry["control"] in ("baseline","refine","lower_cfl","shift_half_cell","reduce_slopes")]
        fig,axes=plt.subplots(2,2,figsize=(11,7),layout="constrained")
        fields=("internal_energy","entropy","pressure","density")
        window=(.46,.54) if test==2 else (.548,.65)
        for entry in chosen:
            x,t,values=load_profile(output/"cases"/entry["name"])
            x=x-(entry["problem"]["initials"]["discontinuity"]-.5)
            inside=(x>=window[0]) & (x<=window[1])
            for field,ax in zip(fields,axes.flat):
                ax.plot(x[inside],values[field][-1][inside],label=f"{entry['control']}, N={entry['cells']}, θ={entry['scale']}")
        baseline=next(entry for entry in chosen if entry["control"]=="baseline")
        rx,rt,ref=load_profile(exact_case(cli,output,baseline["problem"]))
        inside=(rx>=window[0]) & (rx<=window[1])
        for field,ax in zip(fields,axes.flat):
            ax.plot(rx[inside],ref[field][-1][inside],"k--",label="Точное, x0=0.5")
            ax.set(title=LABELS[field],xlabel="x",xlim=window)
            ax.grid(alpha=.25)
        axes[0,0].legend(fontsize=7)
        fig.suptitle(f"Торо {test}, контрольные опыты ГКР; профили совмещены по x0")
        fig.savefig(output/f"toro_{test}_controls.png",dpi=150)
        plt.close(fig)


def plot_histories(output, entries):
    for test in (2,5,"entropy"):
        fig,axes=plt.subplots(1,2,figsize=(11,4),layout="constrained")
        for entry in entries:
            chosen = entry["test"]==test and entry["history"] and entry["control"] in ("baseline","lower_cfl","high_cfl","stable_history")
            if test=="entropy":
                chosen = entry["test"]==test and entry["cells"]==400 and entry["history"] and (
                    entry["control"] in ("high_cfl","stable_history") or
                    (entry["control"]=="high_cfl_reduced_slopes" and entry["scale"]==.5) or
                    (entry["control"]=="high_cfl_other_scheme" and entry["scheme"]==SCHEMES[2]))
            if not chosen:
                continue
            data=np.genfromtxt(output/"cases"/entry["name"]/"history.csv",delimiter=",",names=True)
            first,second=("center_e","center_s") if test==2 else ("shock_pressure_amplitude","tv_entropy") if test==5 else ("max_p_deviation","max_u_deviation")
            label=f"{SHORT_NAMES[entry['scheme']]}, N={entry['cells']}, CFL={entry['cfl']}, θ={entry['scale']}"
            for ax,key in zip(axes,(first,second)):
                valid=np.isfinite(data[key])
                ax.plot(data["time"][valid],data[key][valid],label=label)
                names={"center_e":"Пиковая e в центре", "center_s":"Пиковая s в центре",
                       "shock_pressure_amplitude":"Отклонение p за ударом", "tv_entropy":"TV энтропийной функции",
                       "max_p_deviation":"Максимум |p − 1|", "max_u_deviation":"Максимум |u − 1|"}
                ax.set(xlabel="t",ylabel=names[key])
                ax.grid(alpha=.25)
                if test=="entropy":
                    ax.set_yscale("symlog",linthresh=1e-14)
                    ax.minorticks_off()
        axes[0].legend(fontsize=7)
        fig.savefig(output/f"{test}_history.png",dpi=150)
        plt.close(fig)


def plot_weak_artifacts(cli,output,entries):
    fig,axes=plt.subplots(3,2,figsize=(11,10),layout="constrained")
    for test,pair in zip((1,3,4),axes):
        baseline=next(entry for entry in entries if entry["test"]==test and entry["control"]=="baseline")
        reference=metadata(exact_case(cli,output,baseline["problem"]))
        side="right" if test==4 else "left"
        t=baseline["problem"]["domain"]["t"][1]
        edge=.5+t*float(reference[f"{side}_tail"])
        contact=.5+t*float(reference["contact"])
        lo,hi=sorted((edge,contact))
        for entry in entries:
            selected = entry["test"]==test and entry["control"]=="baseline"
            selected |= entry["test"]==test and entry["control"]=="reduce_slopes" and entry["scheme"]==SCHEMES[2] and entry["scale"]==.5
            if not selected:
                continue
            x,times,values=load_profile(output/"cases"/entry["name"])
            mask=(x>lo+.02)&(x<hi-.02)
            label=SHORT_NAMES[entry["scheme"]]+(" θ=0.5" if entry["scale"]==.5 else "")
            for field,key,ax in zip(("velocity","pressure"),("u_star","p_star"),pair):
                ax.plot(x[mask],values[field][-1][mask]-float(reference[key]),label=label)
                ax.axhline(0,color="black",ls="--",lw=.8)
                ax.set(title=f"Торо {test}, {LABELS[field]}",xlabel="x",ylabel="Отклонение от точного плато")
                ax.grid(alpha=.25)
        pair[0].legend(fontsize=8)
    fig.savefig(output/"weak_plateau_artifacts.png",dpi=150)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout="constrained")
    for entry in entries:
        if entry["test"]!=1 or entry["control"]!="fine_fan":
            continue
        x,t,values=load_profile(output/"cases"/entry["name"])
        mask=(x>.3)&(x<.49)
        axes[0].plot(x[mask],values["density"][-1][mask],label=SHORT_NAMES[entry["scheme"]])
        derivative=np.diff(values["density"][-1])/np.diff(x)
        mid=(x[1:]+x[:-1])/2
        inside=(mid>.3)&(mid<.49)
        axes[1].plot(mid[inside],derivative[inside],label=SHORT_NAMES[entry["scheme"]])
    axes[0].set(xlabel="x",ylabel="Плотность",title="Сод, N=1600, CFL=0.45")
    axes[1].set(xlabel="x",ylabel="Разностный наклон плотности",title="Изменение наклона внутри разрежения")
    for ax in axes:
        ax.grid(alpha=.25)
        ax.legend()
    fig.savefig(output/"sod_fan_slopes.png",dpi=150)
    plt.close(fig)


def export_evidence(rows,output):
    fields=("name","status","final_time","epsilon_n","tv_plus","median_seconds","peak_ratio","peak_entropy",
            "peak_half_height_cells","left_star_pressure_amplitude","left_star_pressure_peak_spacing_cells",
            "left_star_pressure_excess_tv","right_star_pressure_excess_tv","left_fan_entropy_min","right_fan_entropy_min",
            "max_p_deviation","max_u_deviation")
    save_table(output/"evidence.csv",[{key:row.get(key,"") for key in fields} for row in rows])
    smooth=[]
    for scheme in SCHEMES[1:]:
        for scale in (1,.5):
            group=sorted((row for row in rows if row["test"]=="entropy" and row["control"]=="smooth_cost"
                          and row["scheme"]==scheme and row["scale"]==scale),key=lambda row:row["cells"])
            for index,row in enumerate(group):
                order=""
                if index+1<len(group):
                    order=math.log2(float(row["epsilon_n"])/float(group[index+1]["epsilon_n"]))
                smooth.append({key:row[key] for key in ("scheme","scale","cells","epsilon_n","median_seconds")}|{"order_to_2n":order})
    save_table(output/"smooth_orders.csv",smooth)


def plot_smooth_cost(rows,output):
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout="constrained")
    for scheme,scale in ((SCHEMES[1],1),(SCHEMES[2],1),(SCHEMES[2],.5)):
        group=sorted((row for row in rows if row["test"]=="entropy" and row["control"]=="smooth_cost"
                      and row["scheme"]==scheme and row["scale"]==scale),key=lambda row:row["cells"])
        axes[0].loglog([row["cells"] for row in group],[float(row["epsilon_n"]) for row in group],"o-",
                       label=f"{SHORT_NAMES[scheme]}, θ={scale}")
    axes[0].set(xlabel="N",ylabel="Ошибка плотности",title="Цена уменьшения наклонов, CFL=0.45")
    axes[0].minorticks_off()
    for n in (400,800):
        x,t,values=load_profile(output/"cases"/f"entropy_GKR_n{n}_c0.45_s1_smooth_cost")
        exact=1+.2*np.sinc(1/n)*np.sin(2*np.pi*x)
        inside=(x>.15)&(x<.35)
        axes[1].plot(x[inside],values["density"][-1][inside]-exact[inside],label=f"ГКР, N={n}")
    axes[1].set(xlabel="x",ylabel="Численная ошибка плотности",title="Окрестность максимума плотности")
    for ax in axes:
        ax.grid(alpha=.25)
        ax.legend(fontsize=8)
    fig.savefig(output/"smooth_cost.png",dpi=150)
    plt.close(fig)


def write_artifact_summary(rows,output):
    cases={row["name"]:row for row in rows}
    definitions=[
        ("Перегрев в центре Торо-2", "2_GKR_n200_c0.45_s1_baseline", "2_GKR_n200_c0.45_s1_shift_half_cell",
         "peak_ratio", "Производство численной энтропии при сильном разлёте; чувствительность к начальной проекции",
         "Смена схемы, CFL, N, положения разрыва, допуска Римана и силы разлёта",
         "Сдвиг разрыва внутрь ячейки частично ослабляет пик ГКР; эффект зависит от схемы",
         "Формулы схемы сохраняются; универсальное устранение этим приёмом не установлено", "toro_2_controls.png"),
        ("Провал энтропийной функции в веере Торо-2", "2_GK_n200_c0.45_s1_baseline", "2_GKR_n200_c0.45_s1_baseline",
         "left_fan_entropy_min", "Нарушение изоэнтропичности при дискретизации ГК",
         "Смена схемы при одинаковых N и CFL, сгущение сетки",
         "Переход ГК -> ГКР устраняет наблюдаемый провал s ниже 0.4",
         "Порядок гладкой точности повышается; центральный пик энергии становится выше", "toro_2_survey.png"),
        ("Колебания за медленным ударом Торо-5", "5_GKR_n200_c0.45_s1_baseline", "5_GKR_n200_c0.45_s0.5_reduce_slopes",
         "left_star_pressure_amplitude", "Аномалия медленного удара; реконструкция усиливает остаток, существующий у Годунова",
         "CFL, N, сдвиг разрыва, нулевые и половинные наклоны, допуск Римана",
         "Половинные наклоны снижают амплитуду; полного устранения в этих опытах нет",
         "Ошибка плотности увеличивается; гладкий порядок ГКР снижается с 1.91 до 0.99", "toro_5_controls.png"),
        ("Волнистость ГК внутри разрежения Сода", "1_GK_n1600_c0.45_s1_fine_fan", "1_GKR_n1600_c0.45_s1_fine_fan",
         "tv_plus", "Роль первого порядка ГК по времени при реконструкции minmod",
         "ГК -> ГКР при одинаковых N=1600, CFL=0.45 и исходном ограничителе",
         "Предиктор ГКР подавляет наблюдаемую волнистость",
         "Время в данной паре увеличивается примерно на 1 процент; гладкий порядок повышается", "sod_fan_slopes.png"),
        ("Отклонения у хвостов сильных разрежений Торо-3 и Торо-4", "3_GKR_n200_c0.45_s1_baseline", "3_GKR_n800_c0.45_s1_refine",
         "left_star_velocity_amplitude", "Численное формирование разрежения; разделение стартового и накопленного вклада остаётся гипотезой",
         "Изолированное разрежение, нулевые наклоны, CFL, сдвиг, допуск и N",
         "Сгущение сетки частично уменьшает отклонения",
         "Переход N=200 -> 800 увеличивает время примерно в 17 раз", "weak_plateau_artifacts.png"),
        ("Рост акустических возмущений ГК на гладкой волне", "entropy_GK_n400_c0.9_s1_high_cfl", "entropy_GK_n400_c0.45_s1_smooth_cost",
         "max_p_deviation", "Численная неустойчивость ГК при высоком CFL",
         "Сгущение, уменьшение CFL, смена схемы, наклоны и допуск Римана",
         "CFL=0.45 либо переход к ГКР при CFL=0.9 обеспечивают завершение проверенного расчёта",
         "Уменьшение CFL увеличивает число шагов; время сорвавшегося расчёта не сравнивается с полным",
         "entropy_history.png"),
    ]
    table=[]
    for title,before,after,metric,cause,controls,remedy,price,figure in definitions:
        a,b=cases[before],cases[after]
        row={"artifact":title,"before_case":before,"after_case":after,"metric":metric,
             "metric_before":a.get(metric,""),"metric_after":b.get(metric,""),
             "interpretation":cause,"controls":controls,"mitigation":remedy,"price":price,"figure":figure}
        for key in ("status","final_time","epsilon_n","tv_plus","median_seconds"):
            row[key+"_before"]=a.get(key,"")
            row[key+"_after"]=b.get(key,"")
        table.append(row)
    save_table(output/"artifact_summary.csv",table)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--build",type=Path,default=ROOT/"build-benchmark")
    parser.add_argument("--output",type=Path,default=ROOT/"results"/"part6")
    parser.add_argument("--stage",choices=("survey","all","analyze"),default="all")
    args=parser.parse_args()
    cli=(args.build/("solver-cli.exe" if os.name == "nt" else "solver-cli")).resolve()
    output=args.output.resolve()
    (output/"inputs").mkdir(parents=True,exist_ok=True)
    entries=plan(cli,output)
    if args.stage=="survey":
        entries=[entry for entry in entries if entry["control"]=="baseline"]
    (output/"plan.json").write_text(json.dumps(entries,ensure_ascii=False,indent=2),encoding="utf-8")
    rows=[]
    for index,entry in enumerate(entries,1):
        print(f"{index}/{len(entries)} {entry['name']}",flush=True)
        folder=output/"cases"/entry["name"]
        if args.stage!="analyze":
            folder=execute(cli,output,entry["name"],entry["problem"],entry["scheme"],entry["cells"],entry["cfl"],
                           entry["scale"],entry["history"],entry["hypothesis"])
        row=analyze_case(cli,output,entry,folder)
        timing=folder/"timing.json"
        if entry["timed"] and row["status"]=="complete":
            if not timing.exists() and args.stage!="analyze":
                timing.write_text(json.dumps(time_case(cli,output,entry["name"],entry["scale"])),encoding="utf-8")
            if timing.exists():
                row.update(json.loads(timing.read_text()))
        rows.append(row)
        save_table(output/"cases.csv",rows)
    plot_profiles(cli,output,entries)
    if args.stage!="survey":
        plot_histories(output,entries)
        plot_weak_artifacts(cli,output,entries)
        export_evidence(rows,output)
        plot_smooth_cost(rows,output)
        write_artifact_summary(rows,output)
    print(f"Finished {len(rows)} cases; failed calculations: {sum(row['status']!='complete' for row in rows)}",flush=True)


if __name__=="__main__":
    main()
