"""Small helpers for the scripts in this folder: run Elmer, structured meshes, results.

ElmerSolver is taken from the environment variable ELMERSOLVER, from ELMER_HOME/bin,
or from the PATH. Python needs numpy, scipy and matplotlib.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np


def solver() -> str:
    for c in (os.environ.get("ELMERSOLVER"),
              shutil.which("ElmerSolver", path=str(Path(os.environ.get("ELMER_HOME", ".")) / "bin")),
              shutil.which("ElmerSolver")):
        if c:
            return c
    raise SystemExit("ElmerSolver not found: set ELMERSOLVER or ELMER_HOME")


def run(case: Path, text: str, timeout: float = 900, check: bool = True) -> str:
    """Write case.sif, run it and return the log. No normal end is an error."""
    case.mkdir(parents=True, exist_ok=True)
    (case / "case.sif").write_text(text)
    p = subprocess.run([solver(), "case.sif"], cwd=case, capture_output=True, text=True,
                       errors="replace", timeout=timeout)
    log = p.stdout + p.stderr
    (case / "case.log").write_text(log, encoding="utf-8")
    if check and (p.returncode or "ELMER SOLVER FINISHED" not in log):
        raise RuntimeError("ElmerSolver failed in %s\n%s" % (case, log[-3000:]))
    return log


def grid(out: Path, x, y, place=lambda x, y: (x, y), body=None, periodic=False) -> None:
    """Quadrilateral mesh of the tensor grid x, y. Boundaries: 1 bottom (first y),
    2 right, 3 top, 4 left. place maps the grid to space, body(i, j) gives body ids."""
    out.mkdir(parents=True, exist_ok=True)
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x) - 1, len(y) - 1
    cols = nx if periodic else nx + 1

    def node(i, j):
        return (i % cols) + j * cols + 1

    def elem(i, j):
        return i + j * nx + 1
    with open(out / "mesh.nodes", "w") as f:
        for j in range(ny + 1):
            for i in range(cols):
                f.write("%d -1 %.17g %.17g 0\n" % (node(i, j), *place(x[i], y[j])))
    with open(out / "mesh.elements", "w") as f:
        for j in range(ny):
            for i in range(nx):
                f.write("%d %d 404 %d %d %d %d\n" % (elem(i, j), body(i, j) if body else 1, node(i, j),
                                                    node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)))
    b = [(1, elem(i, 0), node(i, 0), node(i + 1, 0)) for i in range(nx)]
    b += [(3, elem(i, ny - 1), node(i + 1, ny), node(i, ny)) for i in range(nx)]
    if not periodic:
        b += [(2, elem(nx - 1, j), node(nx, j), node(nx, j + 1)) for j in range(ny)]
        b += [(4, elem(0, j), node(0, j + 1), node(0, j)) for j in range(ny)]
    with open(out / "mesh.boundary", "w") as f:
        for k, (g, e, p, q) in enumerate(b):
            f.write("%d %d %d 0 202 %d %d\n" % (k + 1, g, e, p, q))
    (out / "mesh.header").write_text("%d %d %d\n2\n404 %d\n202 %d\n" % (
        cols * (ny + 1), nx * ny, len(b), nx * ny, len(b)))


def cells(out: Path, x, y, keep, side) -> np.ndarray:
    """Quadrilateral mesh of the cells of a tensor grid for which keep(xm, ym) is true.
    side(xm, ym) gives the boundary id of every open edge from its middle. Returns nodes."""
    out.mkdir(parents=True, exist_ok=True)
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x) - 1, len(y) - 1
    el = [(i, j) for j in range(ny) for i in range(nx)
          if keep(0.5 * (x[i] + x[i + 1]), 0.5 * (y[j] + y[j + 1]))]
    raw = [[i + j * (nx + 1), i + 1 + j * (nx + 1), i + 1 + (j + 1) * (nx + 1), i + (j + 1) * (nx + 1)]
           for i, j in el]
    used = {k: n + 1 for n, k in enumerate(sorted({k for r in raw for k in r}))}
    xy = np.array([(x[k % (nx + 1)], y[k // (nx + 1)]) for k in used])
    edge: dict = {}
    for e, r in enumerate(raw):
        for a, b in zip(r, r[1:] + r[:1]):
            edge.setdefault((min(a, b), max(a, b)), []).append((e + 1, used[a], used[b]))
    bnd = [v[0] for v in edge.values() if len(v) == 1]
    with open(out / "mesh.nodes", "w") as f:
        for i, (a, b) in enumerate(xy):
            f.write("%d -1 %.17g %.17g 0\n" % (i + 1, a, b))
    with open(out / "mesh.elements", "w") as f:
        for e, r in enumerate(raw):
            f.write("%d 1 404 %s\n" % (e + 1, " ".join(str(used[k]) for k in r)))
    with open(out / "mesh.boundary", "w") as f:
        for k, (e, a, b) in enumerate(bnd):
            f.write("%d %d %d 0 202 %d %d\n" % (k + 1, side(*(0.5 * (xy[a - 1] + xy[b - 1]))), e, a, b))
    (out / "mesh.header").write_text("%d %d %d\n2\n404 %d\n202 %d\n" % (
        len(xy), len(raw), len(bnd), len(raw), len(bnd)))
    return xy


VTU = """Solver {n}
  Exec Solver = After Simulation
  Equation = "Result"
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "{name}"
  Vtu Format = Logical True
  Binary Output = Logical False
  Ascii Output = Logical True
  Single Precision = Logical False
End
"""


def read_vtu(case: Path, name: str) -> dict:
    """Points, quadrilaterals or triangles and nodal fields of the last ASCII vtu file."""
    import xml.etree.ElementTree as ET
    f = sorted(case.rglob(name + "*.vtu"))[-1]
    piece = ET.parse(f).getroot().find(".//Piece")
    out = {}
    for d in piece.iter("DataArray"):
        a = np.array(d.text.split(), float)
        c = int(d.get("NumberOfComponents", 1))
        out[d.get("Name", "points").lower()] = a.reshape(-1, c) if c > 1 else a
    out["points"] = np.array(piece.find("Points/DataArray").text.split(), float).reshape(-1, 3)
    return out


SAVELINE = """Solver {n}
  Exec Solver = {when}
  Equation = "SaveLine{n}"
  Procedure = "SaveData" "SaveLine"
  Filename = "{name}.dat"
{extra}End
"""


def read_line(case: Path, name: str, last: bool = True) -> dict:
    """Columns of a SaveLine or SaveScalars file by variable name."""
    f = case / (name + ".dat")
    names = [s.split(":", 1)[1].strip().removeprefix("value: ").removesuffix(" scalar variable") for s in (case / (name + ".dat.names")).read_text().splitlines()
             if s.strip()[:1].isdigit() and ":" in s]
    d = np.loadtxt(f, ndmin=2)
    return {n: d[:, i] for i, n in enumerate(names)}


def order(h, e) -> float:
    """Convergence order from a least-squares fit."""
    return float(np.polyfit(np.log(h), np.log(e), 1)[0])


def report(gates: dict) -> int:
    for k, v in gates.items():
        print("%-58s %s" % (k, "pass" if v else "FAIL"))
    return 0 if all(gates.values()) else 1
