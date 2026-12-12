"""Render the saved data. No smoothing or interpolation onto new computational grids."""

import argparse
import json
import os
import tempfile
from pathlib import Path

os.environ.setdefault("XDG_CACHE_HOME", str(Path(tempfile.gettempdir()) / "astra-cache"))
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "astra-mpl"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np

from compare import CASES, HERE, data, polar, split_surfaces, taps

BLUE, RED, DARK, GREY = "#007479", "#c4502c", "#14263b", "#657586"
NAMES = dict(wedge="Wedge", naca0012="NACA 0012", flatplate="Flat plate", rae2822="RAE 2822")
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": DARK,
        "axes.labelcolor": DARK,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.titlecolor": DARK,
        "axes.edgecolor": "#bdcbd4",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#e4eaee",
        "axes.axisbelow": True,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "axes.titlepad": 11,
    }
)


def pressure(ax, case, cfg, xy, tags, f, ids):
    if case == "wedge":
        ids = ids[np.argsort(xy[ids, 0])]
        x = xy[ids, 0]
        ax.plot(x, f["Cp"][ids], color=BLUE, lw=2, label="ASTRA nodes")
        ax.plot(x, f["refCp"][ids], "--", color=RED, label="SU2 nodes")
        ax.plot(x, f["CpFlux"][ids], color="#7c63b2", lw=1.3, label="ASTRA wall flux")
        ax.plot(
            [0, 0.5, 0.5, 1.5],
            [0, 0, polar(cfg)["Cp"], polar(cfg)["Cp"]],
            ":",
            lw=1.6,
            color=DARK,
            label="Oblique shock",
        )
        ax.set(xlabel="Lower-wall x (m)", ylabel="$C_p$", xlim=(0, 1.5))
        ax.legend(loc="upper left", fontsize=8)
    elif case == "flatplate":
        length = float(cfg["REYNOLDS_LENGTH"])
        x = xy[ids, 0] / length
        ax.plot(x, 1e3 * f["Cfx"][ids], color=BLUE, lw=2.2, label="ASTRA")
        ax.plot(x, 1e3 * f["refCfx"][ids], "--", color=RED, label="SU2")
        r = np.geomspace(0.0008, 1, 300)
        ax.plot(
            r, 664 / np.sqrt(float(cfg["REYNOLDS_NUMBER"]) * r), ":", color=DARK, label="Blasius"
        )
        ax.scatter(x[0], 1e3 * f["Cfx"][ids[0]], color=BLUE, s=16)
        ax.scatter(x[0], 1e3 * f["refCfx"][ids[0]], color=RED, s=16)
        ax.set_xscale("symlog", linthresh=0.004, linscale=0.4)
        ax.set_yscale("symlog", linthresh=0.55, linscale=0.32)
        ax.set_xticks(
            [0, 0.005, 0.01, 0.05, 0.1, 0.5, 1], ["0", ".005", ".01", ".05", ".1", ".5", "1"]
        )
        ax.set_yticks([0, 0.5, 1, 2, 4, 8, 16], ["0", ".5", "1", "2", "4", "8", "16"])
        ax.set(xlim=(-0.0004, 1.05), ylim=(-0.06, 24), xlabel="x / L", ylabel=r"$10^3\,C_{f,x}$")
        ax.legend()
    else:
        for j, branch in enumerate(split_surfaces(xy, tags[cfg["MARKER_PLOTTING"].strip("() ")])):
            ax.plot(
                xy[branch, 0], f["Cp"][branch], color=BLUE, lw=2.1, label=None if j else "ASTRA"
            )
            ax.plot(xy[branch, 0], f["refCp"][branch], "--", color=RED, label=None if j else "SU2")
        if case == "rae2822":
            x, cp, _ = taps()
            ax.scatter(
                x,
                cp,
                s=15,
                facecolor="white",
                edgecolor=DARK,
                linewidth=0.8,
                label="Experiment",
                zorder=3,
            )
        ax.set(xlabel="x / chord", ylabel="$C_p$", xlim=(-0.015, 1.015))
        ax.invert_yaxis()
        ax.legend(loc="lower center", ncol=3)


def make_figures(source, reference, out):
    metrics = json.loads((out / "metrics.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    conv, rc = plt.subplots(2, 2, figsize=(12, 7.6), layout="constrained")
    field, fc = plt.subplots(2, 2, figsize=(12, 7.4), layout="constrained")
    for ax, res, mach, case in zip(axes.flat, rc.flat, fc.flat, CASES):
        cfg, xy, cells, tags, f, ids = data(case, source, reference)
        m = metrics[case]
        pressure(ax, case, cfg, xy, tags, f, ids)
        model = {"NAVIER_STOKES": "Laminar Navier–Stokes", "RANS": "RANS + SA", "EULER": "Euler"}[
            cfg["SOLVER"]
        ]
        ax.set_title(
            f"{NAMES[case]}     M = {cfg['MACH_NUMBER']}     {model}", loc="left", weight="bold"
        )
        h = np.genfromtxt(source / f"{case}.history.csv", names=True, delimiter=",")
        base = np.loadtxt(
            reference / f"{case}.history.csv", delimiter=",", skiprows=1, usecols=(0, 1)
        )
        res.plot(h["step"], h["logRho"], color=BLUE, lw=2, label="ASTRA")
        res.plot(base[:, 0], base[:, 1], "--", color=RED, label="SU2")
        res.axhline(float(cfg["CONV_RESIDUAL_MINVAL"]), ls=":", color=GREY, label="Deck target")
        timing = m["timing"]
        res.set_title(
            f"{NAMES[case]}     {timing['updates']} updates  ·  {timing['cpu_s']:.3f} CPU s",
            weight="bold",
            loc="left",
        )
        res.set(xlabel="Iteration index", ylabel=r"$\log_{10}$ RMS continuity residual")
        res.legend(loc="upper right")
        # Colour original polygons by the arithmetic mean of vertex Mach numbers.
        limits = {
            "wedge": ((0, 1.5), (0, 1), (1.5, 2.05)),
            "flatplate": ((-0.02, 0.3048), (0, 0.0025), (0, 0.205)),
            "naca0012": ((-0.18, 1.18), (-0.33, 0.4), (0, 1.45)),
            "rae2822": ((-0.18, 1.18), (-0.33, 0.4), (0, 1.45)),
        }
        xlim, ylim, clim = limits[case]
        polys = [xy[c] for c in cells]
        values = np.array([f["Mach"][c].mean() for c in cells])
        pc = PolyCollection(
            polys,
            array=values,
            cmap="viridis",
            clim=clim,
            edgecolors="none",
            antialiaseds=False,
            rasterized=True,
        )
        mach.grid(False)
        mach.add_collection(pc)
        mach.set(xlim=xlim, ylim=ylim, xlabel="x (m)", ylabel="y (m)")
        if case != "flatplate":
            mach.set_aspect("equal")
        if case == "wedge":
            angle = m["oblique"]["theory"]["beta_deg"]
            mach.plot([0.5, 1.5], [0, np.tan(np.deg2rad(angle))], "w--", lw=1.2)
        suffix = {
            "wedge": "   ·   dashed line from theory",
            "flatplate": "   ·   y axis expanded",
        }.get(case, "")
        mach.set_title(NAMES[case] + suffix, weight="bold", loc="left")
        field.colorbar(pc, ax=mach, pad=0.02, shrink=0.78, label="Mach")
    for chart, name, title in [
        (fig, "surfaces", "Surface pressure and skin friction"),
        (conv, "convergence", "Continuity histories and ASTRA median solve times"),
        (field, "mach", "Mach number on the supplied meshes"),
    ]:
        chart.suptitle(title, weight="bold", fontsize=16)
        chart.savefig(out / f"{name}.png", dpi=155)
        plt.close(chart)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=HERE / "results/solver")
    parser.add_argument("--reference", type=Path, default=HERE / "results/reference")
    parser.add_argument("--out", type=Path, default=HERE / "build/comparison")
    args = parser.parse_args()
    make_figures(args.source, args.reference, args.out)
