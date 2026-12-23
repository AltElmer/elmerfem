"""Levelling of a surface that dissolves: one sine against theory, and a height map in 3D.

GATES, fixed before the first run
  1 single sine, 3 wavelengths, with and without reaction resistance: decay of the
    amplitude within 1 % of linear theory, and second order in the mesh size (>= 1.9)
  2 height map: the mesh has the heights of the map (1e-12 m)
  3 height map: every cosine mode decays as theory says for that mode, within 3 %
  4 height map: volume gained by the electrolyte equals the Faraday charge, 0.1 %
CONTROL, must fail gate 1: theory without the reaction resistance

Theory for a wave number k on an anode below an electrolyte layer of thickness h
(cathode, or edge of a diffusion layer, on top):
  J = U / ( h/s + R ),  dh/dt = K J
  da/dt = -K J q / ( 1 + R s q ) a,  q = k coth( k h )
The surface is synthetic and all coefficients are assumed.
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
from scipy.fft import dctn
from scipy.integrate import solve_ivp
from scipy.interpolate import griddata

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pocrun as p  # noqa: E402

WORK = HERE / "work"
K = 55.845e-3 / (2 * 96485.33212 * 7870.0)       # iron, two electrons [m3/C]
S, H, U = 5.0, 0.2e-3, 1.0                       # S/m, m, V

SIF = """Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 4
  Coordinate System = Cartesian {dim}D
  Simulation Type = Transient
  Timestepping Method = BDF
  BDF Order = 1
  Timestep Sizes = Real {dt}
  Timestep Intervals = {n}
  Output Intervals = 0
  Steady State Max Iterations = {it}
  Steady State Min Iterations = {it}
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
  Electric Conductivity = Real {s}
  Youngs Modulus = Real 1
  Poisson Ratio = Real 0.3
End
Solver 1
  Equation = "Potential"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "Potential"
  Calculate Loads = Logical True
{lin1}End
Solver 2
  Equation = "Recession"
  Procedure = "SurfaceRecession" "SurfaceRecession"
End
Solver 3
  Equation = "Mesh Update"
  Procedure = "MeshSolve" "MeshSolver"
  Variable = Mesh Update
  Variable DOFs = {dim}
{lin2}End
Solver 4
  Exec Solver = After Timestep
  Equation = "Scalars"
  Procedure = "SaveData" "SaveScalars"
  Filename = "scal.dat"
  Variable 1 = Time
  Variable 2 = Potential
  Operator 2 = volume
End
{vtu}
Boundary Condition 1
  Target Boundaries(1) = 1
{anode}  Recession Coefficient = Real {K:.17g}
{move}End
Boundary Condition 2
  Target Boundaries(1) = 3
  Potential = Real 0
{hold}End
Boundary Condition 3
  Target Boundaries(2) = 2 4
  Recession Fixed 1 = Logical True
  Mesh Update 1 = Real 0
End
{extra}"""
DIR = "  Linear System Solver = Direct\n  Linear System Direct Method = UMFPack\n"
ITER = ("  Linear System Solver = Iterative\n  Linear System Iterative Method = BiCGStabl\n  BiCGstabl Polynomial Degree = 4\n  Linear System Preconditioning = ILU1\n"
        "  Linear System Convergence Tolerance = 1.0e-11\n  Linear System Max Iterations = 2000\n"
        "  Linear System Abort Not Converged = Logical True\n  Linear System Residual Output = 0\n")


def sif(dim, dt, n, R, it=3) -> str:
    anode = ("  Potential = Real %g\n" % U if R == 0 else
             "  External Conductivity = Real %.17g\n  Current Density = Real %.17g\n" % (1 / R, U / R))
    return SIF.format(dim=dim, dt=dt, n=n, it=it, s=S, K=K, anode=anode, vtu=p.VTU.format(n=5, name="res"),
                      lin1=DIR if dim == 2 else ITER, lin2=DIR if dim == 2 else ITER.replace("1.0e-11", "1.0e-4"),   # the surface itself is exact
                      move="".join("  Mesh Update %d = Equals Recession %d\n" % (i, i) for i in range(1, dim + 1)),
                      hold="".join("  Mesh Update %d = Real 0\n" % i for i in range(1, dim + 1)),
                      extra="" if dim == 2 else "Boundary Condition 4\n  Target Boundaries(1) = 5\n  Recession Fixed 2 = Logical True\n"
                                                "  Mesh Update 2 = Real 0\nEnd\n")


def theory(k, R, t) -> float:
    """Amplitude at time t, start value one."""
    def f(_, y):
        q = k / np.tanh(k * y[0])
        v = K * U / (y[0] / S + R)
        return [v, -v * q / (1 + R * S * q) * y[1]]
    return float(solve_ivp(f, (0, t), [H, 1.0], rtol=1e-10, atol=1e-14).y[1, -1])


def sine(lam, R, nx, n=40) -> dict:
    k, a0 = 2 * np.pi / lam, 2e-3 * lam
    q = k / np.tanh(k * H)
    tend = 0.25 / (K * U / (H / S + R) * q / (1 + R * S * q))        # about 22 % decay
    w = WORK / ("sine_%g_%d_%d" % (1e6 * lam, R > 0, nx))
    x = np.linspace(0, lam / 2, nx + 1)
    ny = max(nx, int(round(nx * 2 * H / lam)))
    p.grid(w / "mesh", x, np.linspace(0, 1, ny + 1), place=lambda a, b: (a, a0 * np.cos(k * a) * (1 - b) + H * b))
    p.run(w, sif(2, tend / n, n, R))
    y = p.read_vtu(w, "res")["points"][:nx + 1]
    g = (y[:, 1] - y[:, 1].mean()) * np.cos(k * y[:, 0])             # the nodes also move sideways
    a = float(np.sum(np.diff(y[:, 0]) * (g[1:] + g[:-1])) * 2 / lam)
    return {"lam": lam, "R": R, "nx": nx, "ratio": a / a0, "theory": theory(k, R, tend), "primary": theory(k, 0.0, tend)}


def heightmap(n=129, size=0.4e-3, sq=1.0e-6) -> tuple:
    """Synthetic rough surface: cosine modes with random size, no slope at the four sides."""
    r = np.random.default_rng(7)
    x = np.linspace(0, size, n)
    z = np.zeros((n, n))
    for i in range(6):
        for j in range(6):
            if 0 < i + j <= 7:
                z += r.normal() / (1 + 0.15 * (i * i + j * j)) * np.outer(np.cos(i * np.pi * x / size), np.cos(j * np.pi * x / size))
    return x, z * sq / np.sqrt(np.mean((z - z.mean()) ** 2))


def brick(out, x, z, nz) -> None:
    """Mesh of bricks between the height map z(x, y) and the plane at H. Boundaries:
    1 map, 3 plane, 4 and 2 the sides with constant x, 5 the sides with constant y."""
    out.mkdir(parents=True, exist_ok=True)
    m = len(x)
    g = np.linspace(0, 1, nz + 1) ** 1.4

    def nd(i, j, k):
        return 1 + i + m * (j + m * k)
    with open(out / "mesh.nodes", "w") as f:
        for k in range(nz + 1):
            for j in range(m):
                for i in range(m):
                    f.write("%d -1 %.17g %.17g %.17g\n" % (nd(i, j, k), x[i], x[j], z[i, j] * (1 - g[k]) + H * g[k]))
    e, bnd = 0, []
    with open(out / "mesh.elements", "w") as f:
        for k in range(nz):
            for j in range(m - 1):
                for i in range(m - 1):
                    e += 1
                    v = [nd(i, j, k), nd(i + 1, j, k), nd(i + 1, j + 1, k), nd(i, j + 1, k)]
                    v += [a + m * m for a in v]
                    f.write("%d 1 808 %s\n" % (e, " ".join(map(str, v))))
                    for ok, b, s in ((k == 0, 1, (0, 1, 2, 3)), (k == nz - 1, 3, (4, 5, 6, 7)), (i == 0, 4, (0, 3, 7, 4)),
                                     (i == m - 2, 2, (1, 2, 6, 5)), (j == 0, 5, (0, 1, 5, 4)), (j == m - 2, 5, (3, 2, 6, 7))):
                        if ok:
                            bnd.append((b, e, *[v[c] for c in s]))
    with open(out / "mesh.boundary", "w") as f:
        for i, b in enumerate(bnd):
            f.write("%d %d %d 0 404 %d %d %d %d\n" % (i + 1, *b))
    (out / "mesh.header").write_text("%d %d %d\n2\n808 %d\n404 %d\n" % (m * m * (nz + 1), e, len(bnd), e, len(bnd)))


def modes(z) -> np.ndarray:
    n = z.shape[0]
    c = dctn(z, type=1) / (n - 1) ** 2
    c[0] /= 2
    c[-1] /= 2
    c[:, 0] /= 2
    c[:, -1] /= 2
    return c


def rough(sq=1.0e-6, R=1.0e-5, n=10) -> dict:
    w = WORK / ("map_%g" % (1e6 * sq))
    x, z = heightmap(sq=sq)
    w.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(w / "heightmap.npz", x=x, z=z)
    X, Z = x[::2], z[::2, ::2]
    brick(w / "mesh", X, Z, 12)
    tend = 30.0
    log = p.run(w, sif(3, tend / n, n, R, it=2))
    m = len(X)
    e = p.read_vtu(w, "res")["points"][:m * m].reshape(m, m, 3)
    nodes = np.loadtxt(w / "mesh/mesh.nodes", max_rows=m * m)
    Q = np.meshgrid(X, X, indexing="ij")                             # the nodes also move sideways
    Z1 = griddata(e[:, :, :2].reshape(-1, 2), (e[:, :, 2] - e[:, :, 2].mean()).ravel(), tuple(Q), method="cubic")
    edge = np.isnan(Z1)                                              # rounding at the four sides
    Z1[edge] = griddata(e[:, :, :2].reshape(-1, 2), (e[:, :, 2] - e[:, :, 2].mean()).ravel(), tuple(Q), method="nearest")[edge]
    depth = float(Z.mean() - e[:, :, 2].mean())
    a, b = modes(Z), modes(Z1)
    size, rows = x[-1], []
    for i in range(6):
        for j in range(6):
            if i + j and abs(a[i, j]) > 0.05 * sq:
                k = np.pi / size * np.hypot(i, j)
                rows.append((k, b[i, j] / a[i, j], theory(k, R, tend)))
    r = p.read_line(w, "scal")
    vol = r[[c for c in r if c.startswith("volume")][0]][-1]
    c = np.outer(*[np.r_[0.5, np.ones(m - 2), 0.5]] * 2) * (X[1] - X[0]) ** 2
    v0 = float(np.sum(c * (H - Z)))
    sa = [float(np.mean(np.abs(q - q.mean()))) for q in (Z, Z1)]
    sq = [float(np.sqrt(np.mean((q - q.mean()) ** 2))) for q in (Z, Z1)]
    return {"X": X, "Z": Z, "Z1": Z1, "rows": np.array(rows), "sa": sa, "sq": sq, "log": log,
            "map": float(np.abs(nodes[:, 4].reshape(m, m).T - Z).max()), "volume": float((vol - v0) / (K * r["res: recession charge"][-1]) - 1),
            "depth": depth}


def main() -> int:
    lams, Rs, ns = (0.1e-3, 0.2e-3, 0.4e-3), (0.0, 2.0e-5), (8, 16, 32)
    todo = [(a, b, c) for a in lams for b in Rs for c in ns]
    with ThreadPoolExecutor(4) as ex:
        jm = [ex.submit(rough, v) for v in (1.0e-6, 0.05e-6)]
        q = list(ex.map(lambda a: sine(*a), todo))
        m, small = [j.result() for j in jm]
    err = np.array([abs(np.log(r["ratio"]) / np.log(r["theory"]) - 1) for r in q]).reshape(3, 2, 3)
    ctl = min(abs(np.log(r["ratio"]) / np.log(r["primary"]) - 1) for r in q if r["R"] > 0 and r["nx"] == ns[-1])
    d = [np.array([np.log(r["ratio"]) for r in q[i * 3:i * 3 + 3]]) for i in range(6)]
    od = [float(np.log2(abs((v[0] - v[1]) / (v[1] - v[2])))) for v in d]
    mode, low = [np.abs(np.log(v["rows"][:, 1]) / np.log(v["rows"][:, 2]) - 1) for v in (m, small)]
    print("decay against theory, finest mesh:", np.array2string(err[:, :, 2], precision=2))
    print("order in the mesh size:", ["%.2f" % v for v in od])
    print("control, no reaction resistance in the theory: %.2f" % ctl)
    print("map: heights %.1e m, %d modes, largest difference %.2e, volume %.1e" % (m["map"], len(mode), mode.max(), m["volume"]))
    print("same map 20 times lower: largest difference %.2e" % low.max())
    print("Sa %.3f -> %.3f um, Sq %.3f -> %.3f um, mean depth %.2f um" % (*[1e6 * v for v in m["sa"] + m["sq"]], 1e6 * m["depth"]))
    gates = {"1 decay of one sine, 1 %": err[:, :, 2].max() < 0.01, "1 second order in the mesh size": min(od) >= 1.9,
             "2 heights of the map": m["map"] < 1e-12, "3 decay of every mode, map with Sq 1 um, 3 %": mode.max() < 0.03,
             "3 the same, map with Sq 0.05 um (added)": low.max() < 0.03,
             "4 volume equals the charge, 0.1 %": abs(m["volume"]) < 1e-3, "control: no reaction resistance fails gate 1": ctl > 0.01}
    (HERE / "levelling.json").write_text(json.dumps({"sine": q, "error": err.tolist(), "order": od, "control": ctl,
        "map": {k: m[k] for k in ("sa", "sq", "map", "volume", "depth")}, "modes": m["rows"].tolist(), "modes_low": small["rows"].tolist(),
        "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    figure(q, m, small, ns)
    return p.report(gates)


def figure(q, m, small, ns):
    f, ax = plt.subplots(1, 4, figsize=(17, 4), constrained_layout=True)
    v = 1e6 * np.abs(np.r_[m["Z"] - m["Z"].mean(), m["Z1"] - m["Z1"].mean()]).max()
    for a, z, t in ((ax[0], m["Z"], "Start, Sq %.2f um" % (1e6 * m["sq"][0])), (ax[1], m["Z1"], "End, Sq %.2f um" % (1e6 * m["sq"][1]))):
        c = a.contourf(1e3 * m["X"], 1e3 * m["X"], 1e6 * (z - z.mean()).T, levels=np.linspace(-v, v, 25), cmap="RdBu_r")
        a.set(aspect="equal", title=t, xlabel="x [mm]", ylabel="y [mm]")
    f.colorbar(c, ax=ax[1], label="height about the mean [um]")
    a = ax[2]
    o = np.argsort(m["rows"][:, 0])
    lam = 2e3 * np.pi / m["rows"][o, 0]
    a.plot(lam, m["rows"][o, 2], color="#777777", label="theory")
    a.plot(lam, m["rows"][o, 1], "o", ms=5, color="#d1495b", label="modes, Sq 1 um")
    o = np.argsort(small["rows"][:, 0])
    a.plot(2e3 * np.pi / small["rows"][o, 0], small["rows"][o, 1], "x", ms=6, color="#00798c", label="modes, Sq 0.05 um")
    a.set(xlabel="wavelength [mm]", ylabel="height left (end / start)", title="Short waves level first")
    a.legend(fontsize=8)
    a.grid(alpha=0.3)
    a = ax[3]
    for i in range(6):
        r = q[3 * i:3 * i + 3]
        a.loglog(ns, [abs(np.log(s["ratio"]) / np.log(s["theory"]) - 1) for s in r], "o-" if r[0]["R"] == 0 else "s--",
                 label="%.1f mm%s" % (1e3 * r[0]["lam"], ", reaction" if r[0]["R"] else ""))
    a.axhline(0.01, color="#777777", lw=0.8)
    a.set(xlabel="elements per half wave", ylabel="error of the decay rate", title="One sine against theory")
    a.set_xticks(ns, [str(v) for v in ns])
    a.minorticks_off()
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    f.savefig(HERE / "levelling.png", dpi=120)
    plt.close(f)


if __name__ == "__main__":
    sys.exit(main())
