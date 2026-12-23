"""Elmer in the memory of Python against ordinary runs with files.

GATES, fixed before the first run
  1 current and potential field of 12 settings equal the file-based runs within 1e-10
  2 no file is written or changed between the first and the last solve in memory
  3 at least 5 times less time per setting than a run with files
CONTROL, must fail gate 1: a new value is set, but not solved for

The case is a cell with a small cathode, a reaction resistance on the anode and a
conductivity that depends on the potential, so each setting needs several iterations.
At the end a root finder looks for the voltage that gives a wanted current.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import brentq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import elmerlib  # noqa: E402
import pocrun as p  # noqa: E402

WORK = HERE / "work"
SIF = """Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 1
  Coordinate System = Cartesian 2D
  Simulation Type = Steady
  Steady State Max Iterations = 1
End
Body 1
  Equation = 1
  Material = 1
End
Equation 1
  Active Solvers(1) = 1
End
Material 1
  Electric Conductivity = Real {s:.17g}
End
Solver 1
  Equation = "Potential"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "Potential"
  Calculate Loads = Logical True
  Nonlinear System Max Iterations = 40
  Nonlinear System Convergence Tolerance = 1.0e-13
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
End
{out}
Boundary Condition 1
  Name = "anode"
  Target Boundaries(1) = 1
  External Conductivity = Variable Potential
    Real MATC "100*(1+0.2*tx)"
  External Potential = Real {u:.17g}
End
Boundary Condition 2
  Name = "cathode"
  Target Boundaries(1) = 3
  Potential = Real 0
End
"""

def mesh(w):
    x = np.linspace(0, 40e-3, 81)
    y = np.linspace(0, 15e-3, 31)
    p.grid(w / "mesh", x, y)
    f = w / "mesh/mesh.boundary"
    n = {int(a.split()[0]): float(a.split()[2]) for a in (w / "mesh/mesh.nodes").read_text().splitlines()}
    rows = [a.split() for a in f.read_text().splitlines()]
    for r in rows:                                          # the cathode covers a third of the top
        if r[1] == "3" and 0.5 * (n[int(r[5])] + n[int(r[6])]) > 13e-3:
            r[1] = "6"
    f.write_text("\n".join(" ".join(r) for r in rows) + "\n")


def by_file(i, u, s) -> tuple:
    w = WORK / ("file%02d" % i)
    mesh(w)
    t0 = time.perf_counter()
    p.run(w, SIF.format(u=u, s=s, out=p.VTU.format(n=2, name="res").replace("End\n", "  Ascii Output Digits = 16\nEnd\n")))
    t = time.perf_counter() - t0
    v = p.read_vtu(w, "res")
    return v["potential"], v["potential loads"], t


def state(w) -> dict:
    return {str(f): (f.stat().st_mtime_ns, f.stat().st_size) for f in w.rglob("*") if f.is_file()}


def linear(memory: bool) -> float:
    """Median time per setting [s] for a linear case with one iteration (added measurement)."""
    w = (WORK / ("linear%d" % memory)).resolve()
    mesh(w)
    s = SIF.replace("Variable Potential\n    Real MATC \"100*(1+0.2*tx)\"", "Real 100").replace("Max Iterations = 40", "Max Iterations = 1")
    t = []
    if memory:
        (w / "case.sif").write_text(s.format(u=1.0, s=1.0, out=""))
        os.chdir(w)
        e = elmerlib.Elmer("case.sif", [f for f in os.environ.get("ELMER_FOLDERS", "").split(os.pathsep) if f])
    for u in np.linspace(1, 6, 7):
        t0 = time.perf_counter()
        if memory:
            e.set("Boundary Condition", 1, "External Potential", u)
            e.solve()
            e.field("Potential Loads")
        else:
            p.run(w, s.format(u=u, s=1.0, out=p.VTU.format(n=2, name="res")))
            p.read_vtu(w, "res")
        t.append(time.perf_counter() - t0)
    return float(np.median(t))


def main() -> int:
    r = np.random.default_rng(3)
    cases = [(float(u), float(s)) for u, s in zip(r.uniform(1, 6, 12), r.uniform(2, 20, 12))]
    with ThreadPoolExecutor(3) as ex:
        ref = list(ex.map(lambda a: by_file(a[0], *a[1]), enumerate(cases)))
    alone = [by_file(20 + i, *c)[2] for i, c in enumerate(cases[:3])]       # time of a run on its own
    lf = linear(False)
    lm = float(subprocess.run([sys.executable, __file__, "linear"], capture_output=True, text=True, check=True).stdout.split()[-1])
    w = (WORK / "memory").resolve()
    mesh(w)
    (w / "case.sif").write_text(SIF.format(u=1.0, s=1.0, out=""))
    os.chdir(w)
    folders = [f for f in os.environ.get("ELMER_FOLDERS", "").split(os.pathsep) if f]
    t0 = time.perf_counter()
    e = elmerlib.Elmer("case.sif", folders)
    load = time.perf_counter() - t0
    before, t, err = None, [], []
    for (u, s), q in zip(cases, ref):
        t0 = time.perf_counter()
        e.set("Boundary Condition", 1, "External Potential", u)
        e.set("Material", 1, "Electric Conductivity", s)
        if before is None:
            before = state(w)
        e.solve()
        t.append(time.perf_counter() - t0)
        phi, load_ = e.field("Potential"), e.field("Potential Loads")
        i = [float(a[a > 0].sum()) for a in (load_, q[1])]
        err.append((float(np.abs(phi - q[0]).max() / np.abs(q[0]).max()), abs(i[0] / i[1] - 1)))
    untouched = before == state(w)
    e.set("Boundary Condition", 1, "External Potential", cases[0][0])
    ctl = float(np.abs(e.field("Potential") - ref[0][0]).max() / np.abs(ref[0][0]).max())
    count = [0]

    def current(u) -> float:
        count[0] += 1
        e.set("Boundary Condition", 1, "External Potential", u)
        e.solve()
        a = e.field("Potential Loads")
        return float(a[a > 0].sum())
    e.set("Material", 1, "Electric Conductivity", 10.0)
    want = 5.0
    t0 = time.perf_counter()
    u = brentq(lambda v: current(v) - want, 0.1, 20.0, xtol=1e-10)
    tr, got = time.perf_counter() - t0, current(u)
    curve = [(v, current(v)) for v in np.linspace(0, 8, 41)]
    x, y, _ = [a.copy() for a in e.nodes()]
    phi = e.field("Potential")
    e.close()
    big = np.array(err).max(0)
    ratio = float(np.median(alone) / np.median(t))
    print("largest difference: potential %.1e, current %.1e" % tuple(big))
    print("load %.2f s, then %.0f ms per setting; a run with files takes %.0f ms (%.0f times)" % (load, 1e3 * np.median(t), 1e3 * np.median(alone), ratio))
    print("added, linear case: %.0f ms in memory, %.0f ms with files (%.1f times)" % (1e3 * lm, 1e3 * lf, lf / lm))
    print("voltage for %.1f A/m: %.6f V in %d solves and %.1f s, current %.9f" % (want, u, count[0] - 42, tr, got))
    gates = {"1 potential and current equal the runs with files, 1e-10": big.max() < 1e-10, "2 no file changed while solving": untouched,
             "3 at least 5 times less time": ratio >= 5, "control: set without solve fails gate 1": ctl > 1e-10}
    (HERE / "results.json").write_text(json.dumps({"difference": big.tolist(), "ms_memory": 1e3 * float(np.median(t)), "ms_files": 1e3 * float(np.median(alone)),
                                                   "ms_linear_memory": 1e3 * lm, "ms_linear_files": 1e3 * lf, "control": ctl, "voltage": u, "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    f, ax = plt.subplots(1, 3, figsize=(14, 3.6), constrained_layout=True)
    c = ax[0].tricontourf(1e3 * x, 1e3 * y, phi, 20, cmap="viridis")
    f.colorbar(c, ax=ax[0], label="potential [V]")
    ax[0].set(aspect="equal", xlabel="x [mm]", ylabel="y [mm]", title="Field read from the memory of Elmer")
    v = np.array(curve)
    ax[1].plot(v[:, 0], v[:, 1], ".-", color="#30638e", label="41 solves in memory")
    ax[1].plot([u], [got], "o", color="#d1495b", label="found: %.3f V for %.0f A/m" % (u, want))
    ax[1].set(xlabel="voltage [V]", ylabel="current [A/m]", title="Current against voltage")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3)
    k = np.arange(2)
    ax[2].bar(k - 0.2, [1e3 * np.median(alone), 1e3 * lf], 0.4, color="#777777", label="run with files")
    ax[2].bar(k + 0.2, [1e3 * np.median(t), 1e3 * lm], 0.4, color="#d1495b", label="in memory")
    ax[2].set_xticks(k, ["about 12 iterations", "one iteration"])
    ax[2].legend(fontsize=8)
    ax[2].set(ylabel="time per setting [ms]", title="Time")
    f.savefig(HERE / "figure.png", dpi=120)
    return p.report(gates)


if __name__ == "__main__":
    if sys.argv[1:] == ["linear"]:
        print(linear(True))
        sys.exit(0)
    sys.exit(main())