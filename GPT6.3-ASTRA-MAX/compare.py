"""Recompute physical checks and timing summaries from archived nodal data."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import median

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree

from mesh import CASES, ROOT, read, require
from timing import HERE


def rms(v):
    return np.sqrt(np.mean(v**2))


def error(u, ref):
    return 100 * (u / ref - 1)


def split_surfaces(xy, edges):
    """Return both branches from LE to TE, classified by mean y, including endpoints."""
    links = {}
    for i, j in edges:
        links.setdefault(i, []).append(j)
        links.setdefault(j, []).append(i)
    require(all(len(adj) == 2 for adj in links.values()), "open airfoil")
    le = min(links, key=lambda i: xy[i, 0])
    te = max(links, key=lambda i: xy[i, 0])
    paths = []
    for neighbor in links[le]:
        path = [le, neighbor]
        while path[-1] != te:
            a, b = links[path[-1]]
            path.append(a if b == path[-2] else b)
            require(len(path) <= len(links), "loop in surface")
        require((np.diff(xy[path, 0]) > 0).all(), "nonmonotone chord")
        paths.append(np.array(path))
    return sorted(paths, key=lambda t: -np.mean(xy[t, 1]))


def data(case, source, ref):
    cfg, _, xy, cells, tags = read(case)
    with np.load(source / f"{case}.npz") as a, np.load(ref / f"{case}.npz") as b:
        fields = dict(a)
        np.testing.assert_array_equal(np.c_[a["x"], a["y"]], xy)
        np.testing.assert_array_equal(b["xy"], xy.astype("f4"))
        fields["refCp"], fields["refMach"] = b["cp"].astype(float), b["mach"].astype(float)
    node_ids = np.unique(tags[cfg["MARKER_PLOTTING"].strip("() ")])
    wall = np.loadtxt(ref / f"{case}.wall.csv", delimiter=",", skiprows=1)
    dist, ids = cKDTree(wall[:, :2]).query(xy[node_ids])
    require(max(dist) < 1.0e-6 and len(np.unique(ids)) == len(ids) == len(wall), "wall mismatch")
    np.testing.assert_allclose(wall[ids, 2], fields["refCp"][node_ids], atol=1.0e-6)
    fields["refCfx"] = np.zeros(len(xy))
    fields["refCfx"][node_ids] = wall[ids, 3]
    fields["Cfx"] = np.zeros(len(xy))
    wall = np.loadtxt(source / f"{case}.wall.csv", delimiter=",", skiprows=1, usecols=[1, 5, 7])
    fields["Cfx"][wall[:, 0].astype(int)] = wall[:, 1]
    fields["CpFlux"] = np.zeros(len(xy))
    fields["CpFlux"][wall[:, 0].astype(int)] = wall[:, 2]
    return cfg, xy, cells, tags, fields, node_ids


def shock(x, cp):
    # Midpoint of the steepest positive recovery segment on the upper side.
    xm = 0.5 * (x[1:] + x[:-1])
    mask = (xm > 0.35) & (xm < 0.8)
    return xm[mask][np.argmax((np.diff(cp) / np.diff(x))[mask])]


def polar(cfg):
    gamma = 1.4
    temp, _, u = map(float, cfg["MARKER_SUPERSONIC_INLET"].strip("() ").split(",")[1:4])
    mach = u / np.sqrt(gamma * 287.058 * temp)
    turn = np.deg2rad(10)

    def residual(beta):
        return 2 / np.tan(beta) * (mach**2 * np.sin(beta) ** 2 - 1) / (
            mach**2 * (gamma + np.cos(2 * beta)) + 2
        ) - np.tan(turn)

    beta = brentq(residual, np.arcsin(1 / mach), np.deg2rad(60))
    m2 = (mach * np.sin(beta)) ** 2
    ratio = 1 + 2 * gamma / (gamma + 1) * (m2 - 1)
    downstream = np.sqrt((1 + 0.2 * m2) / (gamma * m2 - 0.2)) / np.sin(beta - turn)
    return dict(
        M_in=mach,
        beta_deg=np.rad2deg(beta),
        p2_p1=ratio,
        M2=downstream,
        Cp=(ratio - 1) / (0.5 * gamma * float(cfg["MACH_NUMBER"]) ** 2),
    )


def wedge_checks(cfg, xy, fields, nodes):
    exact = polar(cfg)
    x, y = xy.T
    xr = np.unique(np.round(x[(x >= 0.8) & (x <= 1.42)], 12))
    result = {"theory": exact}
    for label, prefix in [("solver", ""), ("SU2", "ref")]:
        cp = fields[prefix + "Cp"]
        front = []
        for xi in xr:
            line = np.where(np.abs(x - xi) < 1e-10)[0]
            line = line[np.argsort(y[line])]
            profile = cp[line] - 0.5 * exact["Cp"]
            crossings = np.where((profile[:-1] > 0) & (profile[1:] <= 0))[0]
            require(len(crossings) == 1, "ambiguous wedge shock")
            j = crossings[0]
            fraction = profile[j] / (profile[j] - profile[j + 1])
            front.append(y[line[j]] * (1 - fraction) + fraction * y[line[j + 1]])
        slope = np.dot(xr - 0.5, front) / np.dot(xr - 0.5, xr - 0.5)
        zone = nodes[(x[nodes] >= 0.9) & (x[nodes] <= 1.4)]
        plateau = np.mean(cp[zone])
        result[label] = dict(
            beta_deg=np.rad2deg(np.arctan(slope)),
            Cp=plateau,
            p2_p1=1 + 0.7 * float(cfg["MACH_NUMBER"]) ** 2 * plateau,
            M2=np.mean(fields[prefix + "Mach"][zone]),
        )
    return result


def taps():
    x, cp = np.loadtxt(HERE / "data/rae2822.csv", delimiter=",", skiprows=1).T
    k = np.argmin(x)
    return x, cp, np.arange(len(x)) <= k


def experiment(xy, branches, fields, out):
    x, meas, upper = taps()
    result = dict(taps=len(x), shock_x=shock(x[upper][::-1], meas[upper][::-1]))
    predictions = []
    for label, key in [("solver", "Cp"), ("SU2", "refCp")]:
        pred = np.empty_like(meas)
        for mask, branch in zip((upper, ~upper), branches):
            pred[mask] = np.interp(x[mask], xy[branch, 0], fields[key][branch])
        predictions.append(pred)
        e = pred - meas
        i = np.argmax(abs(e))
        result[label] = dict(
            RMSE=rms(e),
            MAE=np.mean(abs(e)),
            upper_RMSE=rms(e[upper]),
            lower_RMSE=rms(e[~upper]),
            max_abs=abs(e[i]),
            max_x=x[i],
            max_upper=bool(upper[i]),
            fraction_squared_error=e[i] ** 2 / np.dot(e, e),
            RMSE_x_ge_001=rms(e[x >= 0.01]),
        )
    np.savetxt(
        out / "taps.csv",
        np.column_stack([upper, x, meas, *predictions]),
        delimiter=",",
        fmt=["%d", "%.4f", "%.4f", "%.8g", "%.8g"],
        header="upper,x_c,measured,solver,SU2",
        comments="",
    )
    return result


def compare(case, source, ref, out, bench, su2):
    for fn, digest in su2["sha256"].items():
        require(
            hashlib.sha256((ROOT / case / fn).read_bytes()).hexdigest() == digest, "case changed"
        )
    cfg, xy, _, tags, fields, nodes = data(case, source, ref)
    h = np.genfromtxt(source / f"{case}.history.csv", delimiter=",", names=True)
    final = h[-1]
    require(
        final["converged"] == 1 and final["logRho"] < float(cfg["CONV_RESIDUAL_MINVAL"]),
        "unconverged input",
    )
    result = dict(
        nodes=len(xy),
        logRho=final["logRho"],
        mass=final["mass"],
        energy=final["energy"],
        minRho=min(h["minrho"]),
        minP=min(h["minp"]),
        damped=int(sum(h["damped"])),
        projected=int(sum(h["projected"])),
        fallbacks=int(sum(h["fallback"])),
        force_drift=final["forceDrift"],
        rms=final["rms"],
        sa=final["sa"],
    )
    for key in ("CL", "CD"):
        if key in su2["runs"][0]:
            baseline = su2["runs"][0][key]
            result[key] = dict(
                solver=final[key],
                SU2=baseline,
                delta_percent=error(final[key], baseline),
                extra30_change=bench["extra30"][key] - final[key],
            )
    delta = fields["Cp"] - fields["refCp"]
    result.update(wall_Cp_RMSE=rms(delta[nodes]), Mach_RMSE=rms(fields["Mach"] - fields["refMach"]))
    if case == "wedge":
        result["oblique"] = wedge_checks(cfg, xy, fields, nodes)
    elif case == "flatplate":
        length, re = map(float, (cfg["REYNOLDS_LENGTH"], cfg["REYNOLDS_NUMBER"]))
        x = xy[nodes, 0]
        cf = fields["Cfx"][nodes]
        refcf = fields["refCfx"][nodes]
        mid = (x >= 0.1 * length) & (x <= 0.9 * length)
        theory = 0.664 / np.sqrt(re * x[mid] / length)
        result["plate"] = dict(
            Blasius_CD=1.328 / np.sqrt(re),
            Cf_mid_RMSE_SU2=rms(cf[mid] - refcf[mid]),
            Cf_mid_rel_rms_Blasius=rms(cf[mid] / theory - 1),
            Cf_mid_rel_rms_SU2=rms(cf[mid] / refcf[mid] - 1),
            Cf_first=cf[0],
            SU2_Cf_first=refcf[0],
            first_half_panel_CD_difference=0.5 * (cf[0] - refcf[0]) * (x[1] - x[0]) / length,
        )
    else:
        branches = split_surfaces(xy, tags[cfg["MARKER_PLOTTING"].strip("() ")])
        top = branches[0]
        result["shock_x"] = {
            k: shock(xy[top, 0], fields[v][top]) for k, v in [("solver", "Cp"), ("SU2", "refCp")]
        }
        result["wall_Cp_RMSE_x_le_099"] = rms(delta[nodes[xy[nodes, 0] <= 0.99]])
        if case == "rae2822":
            result["pressure_taps"] = experiment(xy, branches, fields, out)

    def med(runs, key):
        return median(r[key] for r in runs)

    runs, control, base = bench["runs"], bench["control"], su2["runs"]
    result["timing"] = dict(
        updates=med(runs, "updates"),
        cpu_s=med(runs, "iteration_cpu_s"),
        mean_ms=med(runs, "mean_ms"),
        process_s=med(runs, "process_cpu_s"),
        prep_s=bench["prepare_cpu_s"],
        rebuild_cpu_s=med(control, "iteration_cpu_s"),
        reuse_speedup=med(control, "iteration_cpu_s") / med(runs, "iteration_cpu_s"),
        SU2_updates=med(base, "updates"),
        SU2_process_s=med(base, "process_cpu_s"),
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=HERE / "results/solver")
    parser.add_argument("--reference", type=Path, default=HERE / "results/reference")
    parser.add_argument("--out", type=Path, default=HERE / "build/comparison")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    own = json.loads((args.source / "benchmark.json").read_text())["cases"]
    base = json.loads((args.reference / "reference.json").read_text())["cases"]
    results = {c: compare(c, args.source, args.reference, args.out, own[c], base[c]) for c in CASES}
    (args.out / "metrics.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    with (args.out / "timing.csv").open("w") as f:
        writer = csv.DictWriter(f, ["case", *results["wedge"]["timing"]], lineterminator="\n")
        writer.writeheader()
        for name, row in results.items():
            writer.writerow(dict(case=name, **row["timing"]))
    print((args.out / "timing.csv").read_text())
