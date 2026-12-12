"""Run the four independent solvers and test outputs against fixed physical checks."""

from pathlib import Path
import subprocess
import tempfile

import numpy as np

from benchmark import check
from compare import data, experiment, rms, split_surfaces, wedge_checks
from mesh import CASES, require, write
from timing import HERE


def exercise(case, work):
    mesh = work / f"{case}.mesh"
    write(case, mesh)
    cmd = [HERE / "build/flow", mesh, work / "flow"]
    if case == "wedge":
        # A short run must explicitly report non-convergence.
        rc = subprocess.run(cmd + ["--limit", "1"], capture_output=True)
        require(rc.returncode == 2, "iteration cap incorrectly reported success")
    subprocess.run(cmd, check=True)
    hist, field = check(case, work)
    np.testing.assert_array_equal(hist["step"], np.arange(len(hist)))
    require(hist["minrho"][0] == hist["minp"][0] == 1.0, "unexpected freestream")
    require(hist["maxnu"][0] == (3.0 if case == "rae2822" else 0.0), "unexpected SA initial value")
    np.savez(work / f"{case}.npz", **{k: field[k] for k in field.dtype.names})
    (work / "flow.wall.csv").replace(work / f"{case}.wall.csv")
    ref = HERE / "results/reference"
    cfg, xy, _, tags, fields, nodes = data(case, work, ref)
    # These are regression bands for these specific meshes, not accuracy guarantees.
    require(rms(fields["Mach"] - fields["refMach"]) < 0.02, "volume Mach changed")
    require(rms((fields["Cp"] - fields["refCp"])[nodes]) < 0.05, "wall Cp changed")
    force = np.loadtxt(ref / f"{case}.history.csv", delimiter=",", skiprows=1, usecols=-1)[-1]
    require(abs(hist["CD"][-1] / force - 1) < 0.04, "unexpected drag")
    if case != "flatplate":
        lift = np.loadtxt(ref / f"{case}.history.csv", delimiter=",", skiprows=1, usecols=-2)[-1]
        require(abs(hist["CL"][-1] / lift - 1) < 0.03, "unexpected lift")
    if case == "wedge":
        r = wedge_checks(cfg, xy, fields, nodes)
        require(abs(r["theory"]["beta_deg"] - r["solver"]["beta_deg"]) < 0.25, "shock angle")
        require(abs(r["solver"]["p2_p1"] / r["theory"]["p2_p1"] - 1) < 0.005, "pressure ratio")
    if case == "flatplate":
        re = float(cfg["REYNOLDS_NUMBER"])
        require(abs(hist["CD"][-1] * np.sqrt(re) / 1.328 - 1) < 0.06, "plate vs Blasius")
    if case == "rae2822":
        branches = split_surfaces(xy, tags["AIRFOIL"])
        taps = experiment(xy, branches, fields, work)
        require(taps["taps"] == 103 and taps["solver"]["RMSE"] < 0.12, "RAE experiment")


if __name__ == "__main__":
    for name in CASES:
        with tempfile.TemporaryDirectory() as temp:
            exercise(name, Path(temp))
            print(f"PASS {name}", flush=True)
