"""Execute untouched SU2 decks in temporary directories and retain compact data."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile
import numpy as np
from mesh import CASES, ROOT, require
from timing import HERE, measure, pin


def read_vtu(path):
    # SU2 8.6.0 default raw appended arrays, little-endian UInt64 size headers.
    b = path.read_bytes()
    start = b.index(b"_", b.index(b"<AppendedData")) + 1
    header = b[:start]
    require(
        b'header_type="UInt64"' in header
        and b'byte_order="LittleEndian"' in header
        and b'encoding="raw"' in header,
        "unexpected VTU format",
    )
    arrays = {}
    for line in header.splitlines():
        if b'<DataArray type="Float32"' not in line:
            continue
        attrs = dict(re.findall(rb'(\w+)= *"(.*?)"', line))
        offset = start + int(attrs[b"offset"])
        size = int.from_bytes(b[offset : offset + 8], "little")
        data = np.frombuffer(b, dtype="<f4", count=size // 4, offset=offset + 8)
        arrays[attrs[b"Name"].decode()] = data.reshape(
            -1, int(attrs[b"NumberOfComponents"])
        ).squeeze()
    return arrays


def extract(case, work, dest, run):
    log = (work / "run.log").read_text()
    require(
        "Release 8.6.0" in log
        and "All convergence criteria satisfied" in log
        and "Exit Success" in log,
        "reference version or convergence failure",
    )
    rows = [
        [float(x) for x in line.strip("|").split("|")]
        for line in log.split("fluid iteration.")[-1].splitlines()
        if re.match(r"^\|\s*\d+\|\s*[-+0-9.]", line) and len(line.split("|")) >= 7
    ]
    with (work / "history.csv").open() as f:
        hist = list(csv.reader(f, skipinitialspace=True))
    require(
        len(hist) == len(rows) + 1 and all(i == row[0] for i, row in enumerate(rows)),
        "history and screen disagree",
    )
    run.update(
        updates=len(rows),
        last_log_rho=float(hist[-1][3]),
        CD=rows[-1][3 if case == "flatplate" else 4],
    )
    if case != "flatplate":
        run.update(CL=rows[-1][3])
    if dest is None:
        return
    with (dest / f"{case}.history.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow([name.strip() for name in hist[0][2:]] + ["CL", "CD"])
        for record, row in zip(hist[1:], rows):
            writer.writerow(
                [val.strip() for val in record[2:]]
                + (["", row[3]] if case == "flatplate" else row[3:5])
            )
    surface = read_vtu(next(work.glob("surface*.vtu")))
    xy = surface[""][:, :2]
    cp = surface["Pressure_Coefficient"]
    cf = surface.get("Skin_Friction_Coefficient", np.zeros_like(xy))
    np.savetxt(
        dest / f"{case}.wall.csv",
        np.column_stack([xy, cp, cf[:, :2]]),
        fmt="%.9g",
        delimiter=",",
        header="x,y,Cp,Cfx,Cfy",
        comments="",
    )
    volume = read_vtu(work / ("vol_solution.vtu" if case == "flatplate" else "flow.vtu"))
    # Include all original vertices, no gridding or remapping of the solution.
    np.savez_compressed(
        dest / f"{case}.npz",
        xy=volume[""][:, :2],
        mach=volume["Mach"],
        cp=volume["Pressure_Coefficient"],
    )


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--repeat", type=int, default=3)
    args.add_argument("--out", type=Path, default=HERE / "build/reference")
    opt = args.parse_args()
    opt.out.mkdir(parents=True, exist_ok=True)
    binary = shutil.which("SU2_CFD")
    require(binary and opt.repeat > 0, "need SU2_CFD 8.6.0 in PATH and positive repeat count")
    summary = dict(
        core=pin(),
        version="SU2 8.6.0",
        cases={},
        executable_sha256=hashlib.sha256(Path(binary).read_bytes()).hexdigest(),
    )
    for case in CASES:
        (cfg,) = (ROOT / case).glob("*.cfg")
        (mesh,) = (ROOT / case).glob("*.su2")
        hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [cfg, mesh]}
        runs = []
        for n in range(opt.repeat):
            with tempfile.TemporaryDirectory() as work:
                work = Path(work) / case
                shutil.copytree(ROOT / case, work)
                run = measure([binary, cfg.name], work, work / "run.log")
                extract(case, work, opt.out if n == 0 else None, run)
                runs.append(run)
                print(case, n + 1, run, flush=True)
        summary["cases"][case] = dict(sha256=hashes, runs=runs)
    (opt.out / "reference.json").write_text(json.dumps(summary, indent=2) + "\n")
