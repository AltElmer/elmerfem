"""An anode that dissolves in a channel with flow, heat, gas and a surface film.

GATES, fixed before the first run
  1 full case: volume gained by the electrolyte equals the charge times M/(n F rho)
    within 0.1 %, and the difference falls with order 1 or better in the time step
  2 flat anode without film, gas and flow: gap within 0.1 % of the closed form
    g^2 = g0^2 + 2 K s U t
  3 full case: heat carried out by the liquid equals the electric power lost in it
    within 1 %
  4 full case: the hump on the anode gets lower in every time step
CONTROL, must fail gate 2: the anode moves, but the current of the first step is kept

All coefficients are assumed. Voltage is given, the current is a result.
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
from matplotlib.tri import Triangulation  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pocrun as p  # noqa: E402

WORK = HERE / "work"
F = 96485.33212
SIG, RHO, CP, KT, MU = 15.0, 1100.0, 3800.0, 0.6, 1.5e-3
KV = 55.845e-3 / (2 * F * 7870.0)            # iron, two electrons [m3/C]
L, H, HUMP = 20e-3, 2e-3, 0.4e-3             # channel length, gap, height of the hump [m]
U, V0, T0, TEND = 3.0, 0.1, 298.15, 800.0    # V, m/s, K, s

HEAD = """Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 5
  Coordinate System = Cartesian 2D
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
{body}End
Material 1
  Electric Conductivity = {sigma}
  Density = Real %g
  Viscosity = Real %g
  Heat Capacity = Real %g
  Heat Conductivity = Real %g
  Gas Slip Velocity 1 = Real 0
  Gas Slip Velocity 2 = Real 5.0e-4
  Gas Diffusivity = Real 2.0e-6
  Gas Molar Volume = Real 0.0245
  Youngs Modulus = Real 1
  Poisson Ratio = Real 0.3
End
""" % (RHO, MU, CP, KT)
DIR = "  Linear System Solver = Direct\n  Linear System Direct Method = UMFPack\n"
MOVE = """Solver {a}
  Equation = "Recession"
  Procedure = "SurfaceRecession" "SurfaceRecession"
{extra}End
Solver {b}
  Equation = "Mesh Update"
  Procedure = "MeshSolve" "MeshSolver"
  Variable = Mesh Update
  Variable DOFs = 2
""" + DIR + """End
Solver {c}
  Exec Solver = After Timestep
  Equation = "Scalars"
  Procedure = "SaveData" "SaveScalars"
  Filename = "scal.dat"
  Variable 1 = Time
  Variable 2 = Potential
  Operator 2 = volume
  Variable 3 = Recession 2
  Operator 3 = min
  Variable 4 = Recession 2
  Operator 4 = max
End
"""
POT = "Solver {i}\n  Equation = \"Potential\"\n  Procedure = \"StatCurrentSolve\" \"StatCurrentSolver\"\n" \
      "  Variable = \"Potential\"\n  Calculate Loads = Logical True\n" + DIR + "End\n"


def anode(x):
    return HUMP * np.where(np.abs(x - L / 2) < 2e-3, np.cos((x - L / 2) / 4e-3 * np.pi) ** 2, 0.0)


def bc(n, target, text):
    return "Boundary Condition %d\n  Target Boundaries(1) = %d\n%sEnd\n" % (n, target, text)


def flat(n, frozen=False) -> dict:
    """Only the potential and the moving anode."""
    p.grid(WORK / "flat/mesh", np.linspace(0, 2e-3, 5), np.linspace(0, H, 9))
    s = HEAD.format(dt=TEND / n, n=n, it=3, body="", sigma="Real %g" % SIG)
    s += "Equation 1\n  Active Solvers(3) = 1 2 3\nEnd\n" + POT.format(i=1)
    if frozen:
        s = s.replace("Solver 1\n", "Solver 1\n  Exec Solver = Before All\n")
    s += MOVE.format(a=2, b=3, c=4, extra="")
    s += bc(1, 1, "  Potential = Real 1\n  Recession Coefficient = Real %.17g\n  Mesh Update 1 = Equals Recession 1\n"
                  "  Mesh Update 2 = Equals Recession 2\n" % KV)
    s += bc(2, 3, "  Potential = Real 0\n  Mesh Update 1 = Real 0\n  Mesh Update 2 = Real 0\n")
    s += bc(3, 2, "  Recession Fixed 1 = Logical True\n  Mesh Update 1 = Real 0\n")
    s += bc(4, 4, "  Recession Fixed 1 = Logical True\n  Mesh Update 1 = Real 0\n")
    p.run(WORK / "flat", s)
    r = p.read_line(WORK / "flat", "scal")
    t, g = r["time"], r[[k for k in r if k.startswith("volume")][0]] / 2e-3
    return {"t": t, "g": g, "exact": np.sqrt(H ** 2 + 2 * KV * SIG * 1.0 * t)}


def full(n, end=False) -> dict:
    work = WORK / ("full%d%s" % (n, "end" if end else ""))
    x = np.linspace(0, L, 81)
    e = 0.5 * (1 - np.cos(np.pi * np.linspace(0, 1, 17)))
    p.grid(work / "mesh", x, e, place=lambda a, b: (a, anode(np.array(a)) * (1 - b) + H * b))
    s = HEAD.format(dt=TEND / n, n=n, it=6, body="  Body Force = 1\n  Initial Condition = 1\n",
                    sigma="Variable Temperature, Gas Fraction\n    Real MATC \"%g*(1+0.02*(tx(0)-%g))*abs(1-tx(1))^1.5\"" % (SIG, T0))
    s += "Initial Condition 1\n  Temperature = Real %g\n  Velocity 1 = Real %g\n  Potential = Real %g\nEnd\n" % (T0, V0, U - 0.9)
    s += "Body Force 1\n  Joule Heat = Logical True\nEnd\n"
    s += "Equation 1\n  Active Solvers(6) = 2 3 4 5 6 7\n  Convection = Computed\nEnd\n"
    s += "Body 2\n  Name = \"anode surface\"\n  Equation = 2\n  Material = 2\nEnd\nEquation 2\n  Active Solvers(1) = 1\nEnd\n"
    s += ("Material 2\n  Metal Potential = Real %g\n  Equilibrium Potential = Real 0.3\n  Exchange Current Density = Real 5\n"
          "  Anodic Slope = Real 12\n  Cathodic Slope = Real 12\n  Film Resistance = Variable Film Thickness\n"
          "    Real MATC \"30*tx\"\n  Film Generation = Variable Film Current Density\n    Real MATC \"2.0e-12*tx\"\n"
          "  Film Removal Rate = Real 0.05\nEnd\n" % U)
    s += ("Solver 1\n  Equation = \"Film\"\n  Procedure = \"SurfaceFilm\" \"SurfaceFilmSolver\"\n"
          "  Nonlinear System Relaxation Factor = 0.7\n" + DIR + "End\n") + POT.format(i=2)
    s += "Solver 3\n  Equation = \"Gas\"\n  Procedure = \"GasFraction\" \"GasFractionSolver\"\n" + DIR + "End\n"
    s += ("Solver 4\n  Equation = \"Navier-Stokes\"\n  Procedure = \"FlowSolve\" \"FlowSolver\"\n"
          "  Variable = Flow Solution[Velocity:2 Pressure:1]\n  Stabilize = Logical True\n"
          "  Nonlinear System Max Iterations = 3\n  Nonlinear System Newton After Iterations = 1\n"
          "  Nonlinear System Convergence Tolerance = 1.0e-7\n" + DIR + "End\n")
    s += ("Solver 5\n  Equation = \"Heat\"\n  Procedure = \"HeatSolve\" \"HeatSolver\"\n  Variable = Temperature\n"
          "  Stabilize = Logical True\n  Calculate Loads = Logical True\n" + DIR + "End\n")
    s += MOVE.format(a=6, b=7, c=8, extra="  Recession Area At End = Logical True\n" if end else "") + p.VTU.format(n=9, name="res")
    s += p.SAVELINE.format(n=10, when="After Timestep", name="line", extra="  File Append = Logical False\n")
    wall = "  Velocity 1 = Real 0\n  Velocity 2 = Real 0\n"
    s += bc(1, 1, "  Body Id = 2\n  External Conductivity = Equals \"Film Conductance\"\n  Current Density = Equals \"Film Current Load\"\n"
                  "  Recession Coefficient = Real %.17g\n  Mesh Update 1 = Equals Recession 1\n  Mesh Update 2 = Equals Recession 2\n"
                  "  Save Line = Logical True\n%s" % (KV, wall))
    s += bc(2, 3, "  Potential = Real 0\n  Gas Electrons = Real 2\n  Mesh Update 1 = Real 0\n  Mesh Update 2 = Real 0\n" + wall)
    s += bc(3, 4, "  Velocity 1 = Real %g\n  Velocity 2 = Real 0\n  Temperature = Real %g\n  Gas Fraction = Real 0\n"
                  "  Recession Fixed 1 = Logical True\n  Mesh Update 1 = Real 0\n" % (V0, T0))
    s += bc(4, 2, "  Velocity 2 = Real 0\n  Gas Outflow = Logical True\n  Recession Fixed 1 = Logical True\n  Mesh Update 1 = Real 0\n")
    log = p.run(work, s)
    r, v = p.read_line(work, "scal"), p.read_vtu(work, "res")
    vol = r[[k for k in r if k.startswith("volume")][0]]
    a0 = float(np.sum(0.5 * np.diff(x) * ((H - anode(x))[1:] + (H - anode(x))[:-1])))
    q = r["res: recession charge"]
    pt = v["points"]
    out = np.where(np.abs(pt[:, 0] - L) < 1e-9)[0]
    out = out[np.argsort(pt[out, 1])]
    y, u, T = pt[out, 1], v["velocity"][out, 0], v["temperature"][out]
    heat = RHO * CP * np.sum(np.diff(y) * ((u * (T - T0))[1:] * 2 + (u * (T - T0))[:-1] * 2 + u[1:] * (T - T0)[:-1]
                                           + u[:-1] * (T - T0)[1:]) / 6)
    power = float(np.sum(v["potential"] * v["potential loads"]))
    N = len(x)
    line = pt[:N]                                          # the anode nodes are the first ones
    return {"charge": q, "gain": vol - a0, "defect": float((vol[-1] - a0) / (KV * q[-1]) - 1), "heat": float(heat / power - 1),
            "power": power, "field": v, "time": r["time"], "anode": line, "log": log, "work": work, "current": np.diff(np.r_[0, q]) * n / TEND}


def main() -> int:
    ns = [10, 20, 40]
    fl = [flat(n) for n in ns]
    ef = [float(np.abs(f["g"] / f["exact"] - 1).max()) for f in fl]
    fr = flat(40, frozen=True)
    ec = float(np.abs(fr["g"] / fr["exact"] - 1).max())
    print("flat anode: gap error %s, control %.2e" % (["%.1e" % e for e in ef], ec), flush=True)
    with ThreadPoolExecutor(4) as ex:
        jobs = [ex.submit(full, n) for n in ns[::-1]] + [ex.submit(full, n, True) for n in ns[::-1]]
        res = [j.result() for j in jobs]
    r, re = res[2::-1], res[:2:-1]
    de = [abs(q["defect"]) for q in re]
    d = [abs(q["defect"]) for q in r]
    od = p.order(1 / np.array(ns), de)
    b = r[-1]
    data = np.loadtxt(b["work"] / "line.dat")
    ln = p.read_line(b["work"], "line")
    steps = data[:, 0].astype(int)
    hum = []
    for k in np.unique(steps):
        m = steps == k
        X, Y = ln["coordinate 1"][m], ln["coordinate 2"][m]
        hum.append(Y.max() - Y[np.abs(X - L / 2) > 3e-3].mean())
    hum = np.array(hum)
    print("full case: volume against charge %s" % ["%.1e" % e for e in d])
    print("with the area at the end only %s, order %.2f" % (["%.1e" % e for e in de], od))
    print("heat carried out against power %+.2e, power %.1f W/m" % (b["heat"], b["power"]))
    print("hump %.4f -> %.4f mm, current %.1f -> %.1f A/m" % (1e3 * HUMP, 1e3 * hum[-1], b["current"][0], b["current"][-1]))
    print("largest gas fraction %.2f, largest heating %.2f K" % (b["field"]["gas fraction"].max(), b["field"]["temperature"].max() - T0))
    gates = {"1 volume equals the charge, 0.1 %": d[-1] < 1e-3, "1 order 1 in the time step, area at the end": od >= 1.0,
             "2 flat anode: gap against closed form, 0.1 %": ef[-1] < 1e-3, "3 heat balance, 1 %": abs(b["heat"]) < 0.01,
             "4 the hump gets lower in every step": bool((np.diff(np.r_[HUMP, hum]) < 0).all()),
             "control: current of the first step fails gate 2": ec > 1e-3}
    (HERE / "results.json").write_text(json.dumps({
        "steps": ns, "flat_error": ef, "flat_control": ec, "volume_defect": [q["defect"] for q in r], "volume_defect_area_at_end": [q["defect"] for q in re], "order_area_at_end": od,
        "heat": b["heat"], "hump_mm": (1e3 * hum).tolist(), "current": b["current"].tolist(),
        "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    figure(b, hum, steps, ln, ns, d, de, od)
    return p.report(gates)


def figure(b, hum, steps, ln, ns, d, de, od):
    f = plt.figure(figsize=(13, 6.4), constrained_layout=True)
    g = f.add_gridspec(2, 3)
    v = b["field"]
    o = v["offsets"].astype(int)
    c = v["connectivity"].astype(int)
    q = np.array([c[a:e] for a, e in zip(np.r_[0, o[:-1]], o) if e - a == 4])
    T = Triangulation(1e3 * v["points"][:, 0], 1e3 * v["points"][:, 1], np.vstack([q[:, :3], q[:, [0, 2, 3]]]))
    a = f.add_subplot(g[0, :])
    m = a.tripcolor(T, v["gas fraction"], cmap="Blues", shading="gouraud")
    f.colorbar(m, ax=a, label="gas fraction")
    a.tricontour(T, v["temperature"] - T0, levels=np.arange(0.25, 3, 0.25), colors="#d1495b", linewidths=0.8)
    for k, col in zip((1, len(hum) // 2, len(hum)), ("#777777", "#edae49", "#00798c")):
        s = steps == k
        x, y = 1e3 * ln["coordinate 1"][s], 1e3 * ln["coordinate 2"][s]
        i = np.argsort(x)
        a.plot(x[i], y[i], color=col, lw=1.6, label="anode after %.0f s" % b["time"][k - 1])
    a.set(aspect="equal", xlabel="x [mm]", ylabel="y [mm]", title="Channel at the end: gas (blue), heating (red, a line every 0.25 K), cathode on top, flow to the right")
    a.legend(fontsize=8, loc="center left")
    a = f.add_subplot(g[1, 0])
    a.plot(b["time"], 1e3 * hum, color="#00798c")
    a.set(xlabel="time [s]", ylabel="height of the hump [mm]", title="Levelling")
    a = f.add_subplot(g[1, 1])
    a.plot(b["time"], b["current"], color="#d1495b")
    a.set(xlabel="time [s]", ylabel="current [A/m]", title="Current at constant voltage")
    e = f.add_subplot(g[1, 2])
    e.loglog(TEND / np.array(ns), de, "o-", color="#777777", label="area at the end of the step, order %.2f" % od)
    e.loglog(TEND / np.array(ns), d, "o-", color="#30638e", label="mean area over the step (default)")
    e.set_xticks(TEND / np.array(ns), ["%g" % v for v in TEND / np.array(ns)])
    e.minorticks_off()
    e.set(xlabel="time step [s]", ylabel="|volume / (K charge) - 1|", title="Removed volume against Faraday charge")
    e.legend(fontsize=8)
    for x in f.axes[2:]:
        x.grid(alpha=0.3)
    f.savefig(HERE / "figure.png", dpi=120)
    plt.close(f)


if __name__ == "__main__":
    sys.exit(main())
