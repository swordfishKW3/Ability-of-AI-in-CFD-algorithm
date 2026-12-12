"""Cold starts only. No reference solution is ever passed to the flow solver."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
from time import process_time

import numpy as np

from mesh import CASES, ROOT, read, require, write
from timing import HERE, measure, pin


def check(case, work):
    hist = np.genfromtxt(work / "flow.history.csv", names=True, delimiter=",")
    field = np.genfromtxt(work / "flow.csv", names=True, delimiter=",")
    cfg, _, xy, _, tags = read(case)
    require(len(field) == len(xy), f"{case} node count changed")
    np.testing.assert_array_equal(np.c_[field["x"], field["y"]], xy)
    for col in field.dtype.names:
        require(np.isfinite(field[col]).all(), f"nonfinite {col}")
    for col in hist.dtype.names:
        require(np.isfinite(hist[col]).all(), f"nonfinite {col}")
    require((hist["minrho"] > 0).all() and (hist["minp"] > 0).all(), "nonpositive state")
    require((field["nu_ratio"] >= 0).all() and (field["mut_ratio"] >= 0).all(), "negative SA")
    if cfg["SOLVER"] != "EULER":
        wall = np.unique(tags["wall" if case == "flatplate" else "AIRFOIL"])
        for var in ("u", "v", "nu_ratio"):
            require((field[var][wall] == 0).all(), f"{var} wall value")
    last = hist[-1]
    require(
        last["converged"]
        and last["logRho"] < float(cfg["CONV_RESIDUAL_MINVAL"])
        and max(abs(last["mass"]), abs(last["energy"])) < 1e-8
        and last["forceDrift"] < 1e-6,
        "insufficient convergence",
    )
    require(len(hist) == int(last["step"]) + 1 and hist["step"][0] == 0, "incomplete history")
    return hist, field


def run(case, dest, repeats):
    summary = dict(runs=[], control=[])
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        mesh = work / f"{case}.mesh"
        t = process_time()
        write(case, mesh)
        summary["prepare_cpu_s"] = process_time() - t
        base = [HERE / "build/flow", mesh, "flow"]
        for i in range(repeats):
            for variant, flags in [("runs", []), ("control", ["--rebuild"])]:
                r = measure(base + flags, work, work / "run.log")
                h, field = check(case, work)
                last = h[-1]
                r.update(
                    updates=int(last["step"]),
                    iteration_cpu_s=float(last["cpu"]),
                    mean_ms=float(1000 * last["cpu"] / last["step"]),
                    rebuilds=int(h["rebuild"][:-1].sum()),
                    CL=float(last["CL"]),
                    CD=float(last["CD"]),
                )
                summary[variant].append(r)
                print(
                    case,
                    variant,
                    i + 1,
                    r["updates"],
                    "updates",
                    round(r["iteration_cpu_s"], 5),
                    "CPU s",
                    flush=True,
                )
                if i == 0:
                    suffix = "" if variant == "runs" else ".control"
                    shutil.copyfile(work / "flow.history.csv", dest / f"{case}{suffix}.history.csv")
                if variant == "runs" and i == 0:
                    summary["settings"] = (work / "run.log").read_text().splitlines()[0]
                    shutil.copyfile(work / "flow.wall.csv", dest / f"{case}.wall.csv")
                    np.savez_compressed(
                        dest / f"{case}.npz", **{k: field[k] for k in field.dtype.names}
                    )
                    stop = last.copy()
                for k in ("CL", "CD"):
                    require(abs(stop[k] - last[k]) < 2e-6, f"{variant} changed {k}")
        measure(base + ["--extra", "30"], work, work / "run.log")
        h, field = check(case, work)
        require(h[-1]["step"] == stop["step"] + 30, "failed extension check")
        summary["extra30"] = {
            k: float(h[-1][k]) for k in ("step", "logRho", "CL", "CD", "mass", "energy")
        }
        for k in ("CL", "CD"):
            require(abs(h[-1][k] - stop[k]) < 2e-6, f"continued drift in {k}")
        with (work / "flow.history.csv").open() as f:
            lines = f.readlines()
        (dest / f"{case}.extra.csv").write_text(lines[0] + "".join(lines[-30:]))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "build/solver")
    parser.add_argument("--reference", type=Path, default=HERE / "results/reference")
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    require(args.repeat >= 1, "positive repeat count required")
    ref = json.loads((args.reference / "reference.json").read_text())
    args.out.mkdir(exist_ok=True, parents=True)
    cpu = next(
        line.split(":")[-1].strip()
        for line in Path("/proc/cpuinfo").read_text().splitlines()
        if line.startswith("model name")
    )
    report = dict(
        core=pin(),
        cpu=cpu,
        cases={},
        compiler=subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
    )
    for name in CASES:
        for fn, digest in ref["cases"][name]["sha256"].items():
            require(
                hashlib.sha256((ROOT / name / fn).read_bytes()).hexdigest() == digest,
                f"{fn} changed",
            )
        report["cases"][name] = run(name, args.out, args.repeat)
    (args.out / "benchmark.json").write_text(json.dumps(report, indent=2) + "\n")
