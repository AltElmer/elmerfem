"""Current density on electrodes that agrees with the nodal loads.

GATES, fixed before the first run
  1 integral of the density equals the total load within 1e-12 (relative) in 2D,
    3D and axisymmetry, with linear and quadratic elements
  2 a square and a cube with an exact solution and every side an electrode, so that
    all edges are shared: L2 error of the density falls with order 1 or better
  3 the current of every single side converges with order 1.8 or better, although
    its edge nodes are shared
  4 coaxial cylinders in axisymmetry: total current within 0.1 % of 2 pi s h/ln(b/a),
    with both assemblies of StatCurrentSolve
CONTROLS, must fail gate 2: one continuous density (the loads alone), and loads
divided by nodal weights as in "Calculate Boundary Fluxes", which leaves gate 3 open
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pocrun as p  # noqa: E402

WORK = HERE / "work"
SIG = 2.0

SIF = """Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 7
  Coordinate System = {coord}
  Simulation Type = Steady
  Steady State Max Iterations = 1
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Equation 1
  Active Solvers(3) = 1 2 3
End
Material 1
  Electric Conductivity = Real 2.0
End
Solver 1
  Equation = "Potential"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "Potential"
  Calculate Loads = Logical True
  Calculate Boundary Fluxes = Logical True
  Calculate Boundary Weights = Logical True
{asm}  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
End
Solver 2
  Equation = "Density"
  Procedure = "BoundaryFluxDensity" "BoundaryFluxDensity"
{opt}End
Solver 3
  Exec Solver = After Simulation
  Equation = "Scalars"
  Procedure = "SaveData" "SaveScalars"
  Filename = "scal.dat"
End
"""


def quadratic(d: Path) -> None:
    """Turn a mesh of 404 or 808 elements into triangles (303 to 306) or 27-node
    bricks are not needed here: every quadrilateral becomes two 306 triangles."""
    xy = np.loadtxt(d / "mesh.nodes")[:, 2:4]
    el = np.loadtxt(d / "mesh.elements", int)[:, 3:]
    bn = np.loadtxt(d / "mesh.boundary", int)
    pts, mid = [tuple(v) for v in xy], {}

    def m(a, b):
        k = (min(a, b), max(a, b))
        if k not in mid:
            pts.append(tuple(0.5 * (xy[a - 1] + xy[b - 1])))
            mid[k] = len(pts)
        return mid[k]
    tri = []
    for i, (a, b, c, e) in enumerate(el):
        for t in ((a, b, c), (a, c, e)) if i % 2 else ((a, b, e), (b, c, e)):
            tri.append((*t, m(t[0], t[1]), m(t[1], t[2]), m(t[2], t[0])))
    own = {}
    for i, t in enumerate(tri):
        for a, b in ((0, 1), (1, 2), (2, 0)):
            own.setdefault((min(t[a], t[b]), max(t[a], t[b])), i + 1)
    with open(d / "mesh.nodes", "w") as f:
        for i, v in enumerate(pts):
            f.write("%d -1 %.17g %.17g 0\n" % (i + 1, *v))
    with open(d / "mesh.elements", "w") as f:
        for i, t in enumerate(tri):
            f.write("%d 1 306 %s\n" % (i + 1, " ".join(map(str, t))))
    with open(d / "mesh.boundary", "w") as f:
        for i, r in enumerate(bn):
            a, b = r[5], r[6]
            k = (min(a, b), max(a, b))
            f.write("%d %d %d 0 203 %d %d %d\n" % (i + 1, r[1], own[k], a, b, mid[k]))
    (d / "mesh.header").write_text("%d %d %d\n2\n306 %d\n203 %d\n" % (len(pts), len(tri), len(bn), len(tri), len(bn)))


def cube(d: Path, n: int) -> None:
    """Unit cube of n^3 bricks, sides 1..6 = x-, x+, y-, y+, z-, z+."""
    d.mkdir(parents=True, exist_ok=True)
    q = np.linspace(0, 1, n + 1)
    N = n + 1

    def i(a, b, c):
        return a + N * (b + N * c) + 1
    with open(d / "mesh.nodes", "w") as f:
        for c in range(N):
            for b in range(N):
                for a in range(N):
                    f.write("%d -1 %.17g %.17g %.17g\n" % (i(a, b, c), q[a], q[b], q[c]))
    bnd = []
    with open(d / "mesh.elements", "w") as f:
        for c in range(n):
            for b in range(n):
                for a in range(n):
                    e = a + n * (b + n * c) + 1
                    v = [i(a, b, c), i(a + 1, b, c), i(a + 1, b + 1, c), i(a, b + 1, c)]
                    v += [k + N * N for k in v]
                    f.write("%d 1 808 %s\n" % (e, " ".join(map(str, v))))
                    for s, cond, k in ((1, a == 0, (0, 3, 7, 4)), (2, a == n - 1, (1, 2, 6, 5)), (3, b == 0, (0, 1, 5, 4)),
                                       (4, b == n - 1, (3, 2, 6, 7)), (5, c == 0, (0, 1, 2, 3)), (6, c == n - 1, (4, 5, 6, 7))):
                        if cond:
                            bnd.append((s, e, *[v[w] for w in k]))
    with open(d / "mesh.boundary", "w") as f:
        for k, b in enumerate(bnd):
            f.write("%d %d %d 0 404 %d %d %d %d\n" % (k + 1, *b))
    (d / "mesh.header").write_text("%d %d %d\n2\n808 %d\n404 %d\n" % (N ** 3, n ** 3, len(bnd), n ** 3, len(bnd)))


# u = exp(x) cos(y) is harmonic. Flux s du/dn on the sides of the unit square.
SIDE = {1: ("y", 0.0, lambda x, y: 0 * x), 3: ("y", 1.0, lambda x, y: -SIG * np.exp(x) * np.sin(y)),
        2: ("x", 1.0, lambda x, y: SIG * np.exp(x) * np.cos(y)), 4: ("x", 0.0, lambda x, y: -SIG * np.exp(x) * np.cos(y))}
EXACT = {1: 0.0, 3: -SIG * (np.e - 1) * np.sin(1), 2: SIG * np.e * np.sin(1), 4: -SIG * np.sin(1)}
CUBE = {1: 4, 2: 2, 3: 1, 4: 3}                    # side of the cube -> side of the square


def square(n, kind="q1", opt="", asm="") -> dict:
    d = WORK / kind
    three = kind == "cube"
    if three:
        cube(d / "mesh", n)
    else:
        p.grid(d / "mesh", np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
        if kind == "p2":
            quadratic(d / "mesh")
    s = SIF.format(coord="Cartesian 3D" if three else "Cartesian 2D", opt=opt, asm=asm)
    sides = range(1, 7) if three else range(1, 5)
    for b in sides:
        s += ("Boundary Condition %d\n  Target Boundaries(1) = %d\n  Flux Density = Logical True\n" % (b, b) + (
            "  Potential = Variable Coordinate 1, Coordinate 2\n    Real MATC \"exp(tx(0))*cos(tx(1))\"\n"
            if b <= 4 else "") + "End\n")
    s += p.VTU.format(n=4, name="res")
    p.run(d, s)
    v, sc = p.read_vtu(d, "res"), p.read_line(d, "scal")
    x, y = v["points"][:, 0], v["points"][:, 1]
    e2 = l2 = 0.0
    part, dens = {}, {}
    for b in range(1, 5):
        axis, at, fun = SIDE[CUBE[b] if three else b]
        c, o = (y, x) if axis == "y" else (x, y)
        k = np.where(np.abs(c - at) < 1e-9)[0]
        k = k[np.argsort(o[k])]
        j, ex = v["flux density %d" % b][k], fun(x[k], y[k])
        lum = v["potential boundary flux"][k]
        e2 += np.mean((j - ex) ** 2)
        l2 += np.mean((lum - ex) ** 2)
        part[b] = float(sc["res: flux integral %d" % b][0] - EXACT[CUBE[b] if three else b])
        dens[b] = (o[k], j, ex, lum)
    return {"err": float(np.sqrt(e2 / 4)), "lumped": float(np.sqrt(l2 / 4)), "part": max(map(abs, part.values())),
            "sum": float(abs(sc["res: flux balance error"][0])), "dens": dens,
            "side_old": max(abs(sc["res: potential flux over bc %d" % b][0] - EXACT[CUBE[b] if three else b])
                            for b in range(1, 5))}


def coax(vec: bool, quad: bool) -> dict:
    a, b, h = 0.01, 0.03, 0.05
    d = WORK / "coax"
    p.grid(d / "mesh", np.linspace(a, b, 21), np.linspace(0, h, 5))
    if quad:
        quadratic(d / "mesh")
    s = SIF.format(coord="Axi Symmetric", opt="", asm="  Vector Assembly = Logical %s\n" % vec)
    s += "Boundary Condition 1\n  Target Boundaries(1) = 4\n  Potential = Real 1\n  Flux Density = Logical True\nEnd\n"
    s += "Boundary Condition 2\n  Target Boundaries(1) = 2\n  Potential = Real 0\n  Flux Density = Logical True\nEnd\n"
    p.run(d, s + p.VTU.format(n=4, name="res"))
    sc, v = p.read_line(d, "scal"), p.read_vtu(d, "res")
    F = sc["res: flux integral 1"][0]
    ex = 2 * np.pi * SIG * h / np.log(b / a)
    j = v["flux density 1"][np.abs(v["points"][:, 0] - a) < 1e-9]
    return {"total": float(F / ex - 1), "sum": float(abs(sc["res: flux balance error"][0])),
            "density": float(np.abs(j / (ex / (2 * np.pi * a * h)) - 1).max())}


def main() -> int:
    ns = {"q1": [8, 16, 32, 64], "p2": [4, 8, 16, 32], "cube": [4, 8, 16]}
    r = {k: [square(n, k) for n in v] for k, v in ns.items()}
    o = {k: (p.order(1 / np.array(ns[k]), [q["err"] for q in v]), p.order(1 / np.array(ns[k]), [q["part"] for q in v]))
         for k, v in r.items()}
    c = [square(n, "q1", opt="  Flux Without Gradient = Logical True\n") for n in ns["q1"]]
    oc = p.order(1 / np.array(ns["q1"]), [q["err"] for q in c])
    ol = p.order(1 / np.array(ns["q1"]), [q["lumped"] for q in r["q1"]])
    os_ = p.order(1 / np.array(ns["q1"]), [q["side_old"] for q in r["q1"]])
    ax = {(v, q): coax(v, q) for v in (False, True) for q in (False, True)}
    e1 = max([q["sum"] for v in r.values() for q in v] + [q["sum"] for q in ax.values()])
    for k, (a, b) in o.items():
        print("%-5s density order %.2f (last error %.2e), current of one side order %.2f (last error %.1e)" % (
            k, a, r[k][-1]["err"], b, r[k][-1]["part"]))
    print("sum of density against loads %.1e" % e1)
    print("controls: loads alone order %.2f, loads/weights order %.2f, its side currents order %.2f" % (oc, ol, os_))
    for (v, q), t in ax.items():
        print("coaxial, vector assembly %-5s quadratic %-5s total %+.2e  density %.1e  sum %.1e" % (
            v, q, t["total"], t["density"], t["sum"]))
    gates = {"1 integral equals the loads, 1e-12": e1 < 1e-12, "2 density converges, order >= 1": min(a for a, _ in o.values()) >= 1,
             "3 current of single sides, order >= 1.8": min(b for _, b in o.values()) >= 1.8,
             "4 coaxial total, both assemblies, 0.1 %": max(abs(t["total"]) for t in ax.values()) < 1e-3,
             "control: loads alone fail gate 2": oc < 1, "control: loads/weights fail gate 2": ol < 1}
    (HERE / "results.json").write_text(json.dumps({
        "order_density": {k: a for k, (a, _) in o.items()}, "order_side": {k: b for k, (_, b) in o.items()}, "sum": e1,
        "error": {k: [q["err"] for q in v] for k, v in r.items()}, "side": {k: [q["part"] for q in v] for k, v in r.items()},
        "control_order": [oc, ol, os_], "coax": {"vector %s quadratic %s" % k: v for k, v in ax.items()},
        "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    f, a = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True)
    d, k = r["q1"][1]["dens"], c[1]["dens"]
    off = 0.0
    for b, flip in ((1, False), (2, False), (3, True), (4, True)):
        s, j, ex, lum = d[b]
        t = off + (1 - s if flip else s)
        a[0].plot(t, ex, color="k", lw=1, label="exact" if b == 1 else None)
        a[0].plot(t, j, "o", color="#00798c", ms=4, label="this solver" if b == 1 else None)
        a[0].plot(t, k[b][1], "x", color="#d1495b", ms=5, label="loads alone" if b == 1 else None)
        a[0].plot(t, lum, "+", color="#edae49", ms=6, label="loads / weights" if b == 1 else None)
        off += 1
    a[0].set(xlabel="position along the four sides", ylabel="flux density", title="Every side is an electrode, 16 x 16 elements")
    for (n, v), col in zip(r.items(), ("#00798c", "#30638e", "#777777")):
        a[1].loglog(1 / np.array(ns[n]), [q["err"] for q in v], "o-", color=col,
                    label={"q1": "square, linear", "p2": "square, quadratic", "cube": "cube, linear"}[n] + ", order %.1f" % o[n][0])
    a[1].loglog(1 / np.array(ns["q1"]), [q["err"] for q in c], "x-", color="#d1495b", label="loads alone, order %.1f" % oc)
    a[1].loglog(1 / np.array(ns["q1"]), [q["lumped"] for q in r["q1"]], "+-", color="#edae49", label="loads / weights, order %.1f" % ol)
    a[1].set(xlabel="element size", ylabel="error of the density", title="Convergence")
    for x in a:
        x.grid(alpha=0.3)
        x.legend(fontsize=8)
    f.savefig(HERE / "figure.png", dpi=120)
    return p.report(gates)


if __name__ == "__main__":
    sys.exit(main())
