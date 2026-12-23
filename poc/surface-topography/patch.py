"""A rough patch that takes its boundary values from a model of the whole cell.

Model 1 is the cell with a smooth anode. Model 2 is a patch of 1 mm by 0.4 mm on the
anode with the roughness in the mesh. Mesh2MeshSolver writes the potential of model 1
on the edges of the patch. The full model has the same roughness in the mesh of the
whole cell and is the reference.

GATES, fixed before the first run, middle half of the patch
  1 current density at every node within 1 % of the full model
  2 mean current density within 0.5 %
  3 the patch and the smooth cell have at most a third of the nodes of the full model
CONTROLS, must fail gate 1
  a the patch gets the mean current density of the anode instead of the cell's potential
  b the smooth cell alone, without a patch

The voltage is given. The roughness is synthetic and all coefficients are assumed.
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pocrun as p  # noqa: E402

WORK = HERE / "work"
S, U, G = 10.0, 3.0, 2.0e5                    # S/m, V, reaction conductance [S/m2]
L, H, CAT = 40e-3, 10e-3, 15e-3               # cell, and the width of the cathode on top [m]
X0, W, HP, ROUGH = 15e-3, 1.0e-3, 0.4e-3, 1.2e-3   # patch: middle, width, height; half width of the rough part

SOLVE = """Solver {i}
  Equation = "{name}"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "{name}"
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
{extra}End
"""
HEAD = """Check Keywords Warn
Header
  Mesh DB "." "{mesh}"
End
Simulation
  Max Output Level = 4
  Coordinate System = Cartesian 2D
  Simulation Type = Steady
  Steady State Max Iterations = 1
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Equation 1
  Active Solvers({n}) = {act}
End
Material 1
  Electric Conductivity = Real %g
End
""" % S
KIN = "  External Conductivity = Real %g\n  Current Density = Real %g\n" % (G, G * U)


def bc(n, targets, text):
    return "Boundary Condition %d\n  Target Boundaries(%d) = %s\n%sEnd\n" % (n, len(targets), " ".join(map(str, targets)), text)


def profile(x):
    """Rough part around X0: four waves with 0.08 to 0.25 mm and a soft start."""
    s = x - X0
    r = sum(a * np.cos(2 * np.pi * s / w + f) for a, w, f in ((4e-6, 0.25e-3, 0.3), (3e-6, 0.17e-3, 1.9), (2.5e-6, 0.11e-3, 4.0), (1.5e-6, 0.08e-3, 5.1)))
    return r * np.clip((ROUGH - np.abs(s)) / 0.1e-3, 0, 1) * (np.abs(s) < ROUGH)


def graded(first, grow, length):
    d = [first]
    while sum(d) < length:
        d.append(d[-1] * grow)
    return np.r_[0, np.cumsum(d)] * length / sum(d)


def renumber(mesh, new) -> None:
    """new(id, x) gives the boundary number of an edge from its old number and its middle."""
    xy = {int(a.split()[0]): float(a.split()[2]) for a in (mesh / "mesh.nodes").read_text().splitlines()}
    out = []
    for a in (mesh / "mesh.boundary").read_text().splitlines():
        c = a.split()
        c[1] = str(new(int(c[1]), 0.5 * (xy[int(c[5])] + xy[int(c[6])])))
        out.append(" ".join(c))
    (mesh / "mesh.boundary").write_text("\n".join(out) + "\n")


def full() -> dict:
    w = WORK / "patch_full"
    fine = np.arange(X0 - ROUGH - 0.05e-3, X0 + ROUGH + 0.05e-3 + 1e-9, 4e-6)
    x = np.r_[fine[0] - graded(4e-6, 1.12, fine[0])[:0:-1], fine, fine[-1] + graded(4e-6, 1.12, L - fine[-1])[1:]]
    x[0], x[-1] = 0.0, L
    y = np.r_[graded(2e-6, 1.10, H / 2), H - graded(0.02e-3, 1.15, H / 2)[-2::-1]] / H     # fine at the edge of the cathode as well
    p.grid(w / "mesh", x, y, place=lambda a, b: (a, float(profile(np.array(a))) * (1 - b) + H * b))
    renumber(w / "mesh", lambda i, m: 5 if i == 3 and m > CAT else i)
    s = HEAD.format(mesh="mesh", n=1, act="1") + SOLVE.format(i=1, name="Potential", extra="") + p.VTU.format(n=2, name="res")
    p.run(w, s + bc(1, [1], KIN) + bc(2, [3], "  Potential = Real 0\n"))
    v = p.read_vtu(w, "res")
    return {"x": x, "j": G * (U - v["potential"][:len(x)]), "nodes": len(v["points"]), "v": v}


def coupled(name="patch", flux=None) -> dict:
    """Smooth cell on one mesh and the patch on another, in one run."""
    w = WORK / ("patch_" + name)
    e = np.r_[CAT - graded(0.02e-3, 1.15, CAT)[::-1], CAT + graded(0.02e-3, 1.15, L - CAT)[1:]]
    e[0], e[-1] = 0.0, L
    y = np.r_[graded(0.05e-3, 1.15, H / 2), H - graded(0.02e-3, 1.15, H / 2)[-2::-1]]
    p.grid(w / "cell", e, y)
    renumber(w / "cell", lambda i, m: {1: 11, 3: 13 if m < CAT else 15}.get(i, i + 10))
    x = np.arange(X0 - W / 2, X0 + W / 2 + 1e-9, 4e-6)
    p.grid(w / "patch", x, graded(2e-6, 1.10, HP) / HP, place=lambda a, b: (a, float(profile(np.array(a))) * (1 - b) + HP * b))
    s = HEAD.format(mesh="patch", n=3, act="1 2 3")
    s += SOLVE.format(i=1, name="Cell Potential", extra="  Mesh = \"cell\"\n")
    s += ("Solver 2\n  Equation = \"Transfer\"\n  Procedure = \"Mesh2MeshSolver\" \"Mesh2MeshSolver\"\n  Mesh = \"cell\"\n"
          "  Mesh Enforce Local Copy = Logical False\n  Target Mesh Solver Index = Integer 3\n  Variable 1 = \"Cell Potential\"\n  Target Variable 1 = \"From Cell\"\nEnd\n")
    s += SOLVE.format(i=3, name="Potential", extra="  Exported Variable 1 = From Cell\n")
    s += p.VTU.format(n=4, name="res")
    s += bc(1, [11], KIN) + bc(2, [13], "  Cell Potential = Real 0\n") + bc(3, [1], KIN)
    s += bc(4, [2, 3, 4], "  Potential = Equals \"From Cell\"\n") if flux is None else bc(4, [3], "  Current Density = Real %.17g\n" % -flux)
    log = p.run(w, s)
    v, c = p.read_vtu(w, "patch_res"), p.read_vtu(w, "cell_res")
    j = G * (U - v["potential"][:len(x)])
    jc = G * (U - c["cell potential"][:len(e)])
    return {"x": x, "j": j, "xc": e, "jc": jc, "nodes": len(v["points"]) + len(c["points"]), "log": log, "v": v,
            "mean": float(np.sum(np.diff(e) * (jc[1:] + jc[:-1]) / 2) / L)}


def main() -> int:
    with ThreadPoolExecutor(2) as ex:
        a, b = ex.submit(full), ex.submit(coupled)
        f, c = a.result(), b.result()
    o = coupled("mean", c["mean"])
    m = np.abs(c["x"] - X0) <= W / 4 + 1e-9
    x = c["x"][m]
    ref = np.interp(x, f["x"], f["j"])
    err = float(np.abs(c["j"][m] / ref - 1).max())
    mean = float(c["j"][m].mean() / ref.mean() - 1)
    ea = float(np.abs(o["j"][m] / ref - 1).max())
    eb = float(np.abs(np.interp(x, c["xc"], c["jc"]) / ref - 1).max())
    print("current density in the patch %.0f to %.0f A/m2, mean of the anode %.0f" % (ref.min(), ref.max(), c["mean"]))
    print("patch against full model: largest %.2e, mean %+.2e" % (err, mean))
    print("nodes: %d with the patch, %d in the full model" % (c["nodes"], f["nodes"]))
    print("controls: mean current density of the anode %.2f, smooth cell alone %.3f" % (ea, eb))
    gates = {"1 current density at every node, 1 %": err < 0.01, "2 mean, 0.5 %": abs(mean) < 0.005,
             "3 at most a third of the nodes": 3 * c["nodes"] <= f["nodes"], "control a: mean of the anode fails gate 1": ea > 0.01,
             "control b: smooth cell alone fails gate 1": eb > 0.01}
    (HERE / "patch.json").write_text(json.dumps({"largest": err, "mean": mean, "nodes": [c["nodes"], f["nodes"]], "control_a": ea, "control_b": eb,
                                                 "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    g, ax = plt.subplots(1, 3, figsize=(15, 4), constrained_layout=True)
    ax[0].plot(1e3 * c["xc"], 1e-4 * c["jc"], color="#30638e")
    ax[0].axvspan(1e3 * (X0 - W / 2), 1e3 * (X0 + W / 2), color="#edae49", alpha=0.6, label="patch")
    ax[0].set(xlabel="x [mm]", ylabel="current density [A/cm2]", title="Smooth cell, cathode above x < 15 mm")
    ax[0].legend(fontsize=8)
    k = np.abs(f["x"] - X0) < W / 2
    ax[1].plot(1e3 * f["x"][k], 1e-4 * f["j"][k], color="#777777", lw=3, label="full model")
    ax[1].plot(1e3 * c["x"], 1e-4 * c["j"], color="#d1495b", lw=1, label="patch")
    ax[1].plot(1e3 * c["xc"], 1e-4 * c["jc"], "--", color="#30638e", label="smooth cell")
    ax[1].set(xlim=(1e3 * (X0 - W / 2), 1e3 * (X0 + W / 2)), ylim=(1e-4 * ref.min() * 0.97, 1e-4 * ref.max() * 1.03),
              xlabel="x [mm]", ylabel="current density [A/cm2]", title="On the rough anode")
    ax[1].legend(fontsize=8)
    d = 100 * np.abs(c["j"] / np.interp(c["x"], f["x"], f["j"]) - 1)
    ax[2].semilogy(1e3 * c["x"], d, color="#d1495b")
    ax[2].axhline(1, color="#777777", lw=0.8)
    ax[2].axvspan(1e3 * (X0 - W / 4), 1e3 * (X0 + W / 4), color="#00798c", alpha=0.12, label="middle half, used for the gate")
    ax[2].set(xlabel="x [mm]", ylabel="difference [%]", title="Patch against full model")
    ax[2].legend(fontsize=8)
    for q in ax:
        q.grid(alpha=0.3)
    g.savefig(HERE / "patch.png", dpi=120)
    return p.report(gates)


if __name__ == "__main__":
    sys.exit(main())
