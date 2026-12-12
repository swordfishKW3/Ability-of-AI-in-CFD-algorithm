"""Read the four SU2 decks, audit topology, and construct median duals."""

from collections import defaultdict
from pathlib import Path
import argparse
import re
import numpy as np

ROOT = Path(__file__).resolve().parent.parent / "cases"
CASES = ("wedge", "naca0012", "flatplate", "rae2822")
MODELS = ("EULER", "EULER", "NAVIER_STOKES", "RANS")
BC = {
    "EULER": "slip",
    "SYM": "slip",
    "HEATFLUX": "wall",
    "FAR": "far",
    "INLET": "inlet",
    "SUPERSONIC_INLET": "supersonic",
    "OUTLET": "outlet",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(case):
    directory = ROOT / case
    (cfg,) = directory.glob("*.cfg")
    conf = {}
    for line in cfg.read_text().splitlines():
        line = line.partition("%")[0]
        if "=" in line:
            key, value = line.split("=", 1)
            conf[key.strip()] = value.strip()
    require(
        conf["SOLVER"] == MODELS[CASES.index(case)]
        and conf.get("KIND_TURB_MODEL", "NONE") == ("SA" if case == "rae2822" else "NONE")
        and conf["MATH_PROBLEM"] == "DIRECT"
        and conf["MESH_FORMAT"] == "SU2",
        "unsupported deck",
    )
    boundary = {}
    for key, kind in BC.items():
        tokens = re.findall(r"[^,()\s]+", conf.get("MARKER_" + key, ""))
        stride = {"wall": 2, "outlet": 2, "inlet": 6, "supersonic": 6}.get(kind, 1)
        for i in range(0, len(tokens), stride):
            name = tokens[i]
            args = list(map(float, tokens[i + 1 : i + stride]))
            require(name not in boundary and len(args) == stride - 1, name)
            if kind == "wall":
                require(args == [0.0], "only adiabatic walls")
            if kind in ("inlet", "supersonic"):
                require(args[3:] == [0.0, 0.0] and args[2] > 0, "x inlet only")
            boundary[name] = kind, args
    cells, tags = [], {}
    with (directory / conf["MESH_FILENAME"]).open() as f:
        for line in f:
            if "=" not in line:
                continue
            key, val = map(str.strip, line.split("=", 1))
            if key == "NDIME":
                require(int(val) == 2, "only 2D")
            elif key == "NPOIN":
                xy = np.array([next(f).split()[:2] for _ in range(int(val))], float)
            elif key == "NELEM":
                for _ in range(int(val)):
                    row = list(map(int, next(f).split()))
                    cells.append(row[1 : 1 + {5: 3, 9: 4}[row[0]]])
            elif key == "NMARK":
                nmark = int(val)
            elif key == "MARKER_TAG":
                require(val not in tags, val)
                edges = tags[val] = []
                for _ in range(int(next(f).split("=")[1])):
                    t, a, b = map(int, next(f).split()[:3])
                    require(t == 3, "only linear boundary faces")
                    edges.append((a, b))
    require(nmark == len(tags) and tags.keys() == boundary.keys(), "marker mismatch")
    require(set(i for c in cells for i in c) == set(range(len(xy))), "vertex indices")
    return conf, boundary, xy, cells, tags


def key(i, j):
    return (i, j) if i < j else (j, i)


def dual(xy, cells, tags):
    vol = np.zeros(len(xy))
    faces = defaultdict(list)
    rev = 0
    for c in cells:
        x, y = xy[c].mean(0)
        for i, j in zip(c, c[1:] + c[:1]):
            xi, yi = xy[i]
            xj, yj = xy[j]
            nx, ny = y - (yi + yj) / 2, (xi + xj) / 2 - x
            area = (xj - xi) * nx + (yj - yi) * ny
            require(area > 0, f"inverted or degenerate at {i},{j}")
            vol[i] += area / 4
            vol[j] += area / 4
            faces[key(i, j)].append((i, j, nx, ny))
    bfaces, interior = [], []
    for t, edges in tags.items():
        for i, j in edges:
            ((a, b, nx, ny),) = faces.pop(key(i, j))
            rev += int(i != a)
            dx, dy = xy[b] - xy[a]
            bfaces.append((a, b, dy, -dx, t))
            interior.append((a, b, nx, ny))
    for (i, j, nx, ny), (a, b, mx, my) in faces.values():
        require(i == b and j == a, "inconsistent neighbors")
        interior.append((i, j, nx - mx, ny - my))
    # Each dual volume must close, including half of each exterior segment.
    closure = np.zeros_like(xy)
    scale = np.zeros(len(xy))
    for edges, factor, sign in [(interior, 1, -1), (bfaces, 0.5, 1)]:
        cols = np.asarray([e[:4] for e in edges])
        normal = factor * cols[:, 2:]
        for idx, s in [(0, 1), (1, sign)]:
            ids = cols[:, idx].astype(int)
            np.add.at(closure, ids, s * normal)
            np.add.at(scale, ids, np.linalg.norm(normal, axis=1))
    err = (np.linalg.norm(closure, axis=1) / scale).max()
    require(err < 1e-9 and min(vol) > 0, "open dual")
    print(
        f"{len(vol)} nodes, {len(cells)} cells, {len(interior)} edges, "
        f"{len(bfaces)} boundary segments ({rev} reoriented), max closure {err:.2g}"
    )
    return vol, interior, bfaces


def parameters(case, conf, boundary):
    """Use rho_inf, sqrt(R*T_inf), 1 metre as scales, even for dimensional decks."""
    mach = float(conf["MACH_NUMBER"])
    temp = float(conf["FREESTREAM_TEMPERATURE"])
    speed = np.sqrt(287.058 * temp)
    mu_dim = 1.716e-5 * (temp / 273.15) ** 1.5 * (273.15 + 110.4) / (temp + 110.4)
    mu = 0.0
    if "REYNOLDS_NUMBER" in conf:
        mu = mach * np.sqrt(1.4) * float(conf["REYNOLDS_LENGTH"]) / float(conf["REYNOLDS_NUMBER"])
        pressure = mu_dim * speed / mu
    else:
        pressure = float(conf["FREESTREAM_PRESSURE"])
    bc = {}
    for name, (kind, args) in boundary.items():
        p = t = u = 0.0
        if kind in ("inlet", "supersonic"):
            t, p, u = args[0] / temp, args[1] / pressure, args[2] / speed
        elif kind == "outlet":
            p = args[0] / pressure
        bc[name] = (kind, p, t, u)
    # SU2 reports an integrated continuity residual. Dimensional runs use
    # rho_inf * sqrt(R T_inf), NACA's pressure-one scaling uses unit flux.
    scale = (
        1.0 if conf.get("REF_DIMENSIONALIZATION") == "FREESTREAM_PRESS_EQ_ONE" else pressure / speed
    )
    return [
        case,
        mach,
        float(conf["AOA"]),
        temp,
        mu,
        float(conf["REF_AREA"]),
        scale,
        float(conf["CONV_RESIDUAL_MINVAL"]),
    ], bc


def write(case, dest):
    conf, boundary, xy, cells, tags = read(case)
    print(case, conf["SOLVER"], conf["MACH_NUMBER"], conf["AOA"], ",".join(tags))
    vol, interior, bfaces = dual(xy, cells, tags)
    params, bc = parameters(case, conf, boundary)
    distance = np.full(len(vol), np.inf)
    normals = defaultdict(lambda: np.zeros(2))
    for i, j, nx, ny, t in bfaces:
        normals[i, t] += [nx / 2, ny / 2]
        normals[j, t] += [nx / 2, ny / 2]
        if case == "rae2822" and bc[t][0] == "wall":
            dx, dy = xy[j] - xy[i]
            x, y = (xy - xy[i]).T
            r = np.clip((x * dx + y * dy) / (dx * dx + dy * dy), 0.0, 1.0)
            np.minimum(distance, np.hypot(x - r * dx, y - r * dy), out=distance)
    distance[~np.isfinite(distance)] = 0.0
    # Permute the linear system only. No change to mesh, states or output IDs.
    order = np.arange(len(xy))
    if case in ("naca0012", "rae2822"):
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import reverse_cuthill_mckee, dijkstra

        ed = np.asarray(interior, dtype=float)[:, :2].astype(int)
        system = csr_matrix((np.ones(len(ed)), ed.T), shape=(len(xy), len(xy)))
        system = system + system.T
        if case == "naca0012":
            order = reverse_cuthill_mckee(system, symmetric_mode=True)
        else:
            wall = np.unique(tags["AIRFOIL"])
            depth = dijkstra(system, indices=wall, min_only=True, unweighted=True)
            order = np.lexsort((np.arctan2(xy[:, 1], xy[:, 0] - 0.5), depth))
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w") as f:
        print(*params, file=f)
        print(len(xy), len(interior), len(normals), file=f)
        np.savetxt(f, np.column_stack((xy, vol, distance)), fmt="%.17g")
        np.savetxt(f, interior, fmt="%d %d %.17g %.17g")
        for (i, t), (nx, ny) in normals.items():
            print(i, nx, ny, t, *bc[t], file=f)
        np.savetxt(f, order, fmt="%d")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", nargs="*", default=CASES)
    parser.add_argument("--out", type=Path, default=Path("build"))
    args = parser.parse_args()
    for name in args.case:
        write(name, args.out / f"{name}.mesh")
