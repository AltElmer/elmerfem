"""Gas in an electrolytic cell: source, rise, buoyancy, conductivity and trapping.

GATES, fixed before the first run
  1 closed cell, gas from Faraday's law: gas in the liquid equals I Vm t / (z F)
    within 1e-8 (relative)
  2 open cell with the flow it drives: gas made - gas lost - growth within 1e-6 of
    the gas made, summed over the run
  3 uniform void: resistance within 1e-8 of L / (s0 (1-a)^1.5)
  4 a column of height H cleared by bubbles of slip velocity us: half of the gas is
    gone after H/(2 us) and 95 % after 0.95 H/us within 1 %, for three heights and
    three velocities
  5 cup with gas made on its inside, after 4 s: upside down it traps gas (trap map not empty),
    upright it does not, and the trapped cup holds at least ten times more gas
  6 uniform void in a closed box with buoyancy: no flow, below 1e-6 m/s
CONTROLS, must fail: constant conductivity in gate 3, half the slip velocity in gate 4

Slip velocity, dispersion and hindrance are assumed. They depend on bubble size.
"""
from __future__ import annotations

import json
import sys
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
SIG, VM, F = 15.0, 0.0245, 96485.33212      # S/m, m3/mol at 25 C and 1 atm, C/mol
RHO, MU, G = 1100.0, 1.5e-3, 9.81

HEAD = """Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 5
  Coordinate System = Cartesian 2D
{sim}End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
{body}End
Equation 1
  Active Solvers({n}) = {act}
End
Material 1
  Electric Conductivity = Variable Gas Fraction
    Real MATC "{sigma}"
  Gas Slip Velocity 1 = Real 0
  Gas Slip Velocity 2 = Real {us}
  Gas Diffusivity = Real {diff}
  Gas Hindrance Exponent = Real {hin}
  Gas Molar Volume = Real 0.0245
  Density = Real 1100
  Viscosity = Real 1.5e-3
End
Solver 1
  Equation = "Potential"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "Potential"
  Calculate Loads = Logical True
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
End
Solver 2
  Equation = "Gas"
  Procedure = "GasFraction" "GasFractionSolver"
  Calculate Gas Trap = Logical True
{vel}  Nonlinear System Max Iterations = {nl}
  Nonlinear System Convergence Tolerance = 1.0e-10
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
End
"""
FLOW = """Solver 3
  Equation = "Navier-Stokes"
  Procedure = "FlowSolve" "FlowSolver"
  Variable = Flow Solution[Velocity:2 Pressure:1]
  Stabilize = Logical True
  Nonlinear System Max Iterations = 4
  Nonlinear System Convergence Tolerance = 1.0e-8
  Nonlinear System Newton After Iterations = 2
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
End
"""
SCAL = """Solver {n}
  Exec Solver = After Timestep
  Equation = "Scalars"
  Procedure = "SaveData" "SaveScalars"
  Filename = "scal.dat"
  Variable 1 = Time
End
"""
BRUG = "%g*abs(1-tx)^1.5" % SIG


def bc(n, targets, text):
    return "Boundary Condition %d\n  Target Boundaries(%d) = %s\n%sEnd\n" % (
        n, len(targets), " ".join(map(str, targets)), text)


def sim(dt, n, order=1):
    return ("  Simulation Type = Transient\n  Timestepping Method = BDF\n  BDF Order = %d\n  Timestep Sizes = %.17g\n"
            "  Timestep Intervals = %d\n  Output Intervals = 0\n  Steady State Max Iterations = 1\n" % (order, dt, n))


STEADY = "  Simulation Type = Steady\n  Steady State Max Iterations = 1\n"


def closed(volt=2.0, T=2.0, n=20):
    """Cathode at the bottom of a closed cell, gas rises and stays under the lid."""
    w, h = 10e-3, 20e-3
    p.grid(WORK / "closed/mesh", np.linspace(0, w, 11), np.linspace(0, h, 41))
    s = HEAD.format(sim=sim(T / n, n), body="", n=2, act="1 2", sigma=SIG, us=0.01, diff=1e-5, hin=0, vel="", nl=1)
    s += SCAL.format(n=3) + bc(1, [1], "  Potential = Real 0\n  Gas Electrons = Real 2\n") + bc(
        2, [3], "  Potential = Real %g\n" % volt)
    p.run(WORK / "closed", s)
    r = p.read_line(WORK / "closed", "scal")
    return float(r["res: gas volume"][-1] / (SIG * volt / h * w * VM / (2 * F) * T) - 1)


def lifted(volt=1.0, T=4.0, n=100):
    """Vertical cathode: gas curtain, the flow it drives and the higher resistance."""
    w, h = 10e-3, 40e-3
    x = w * (np.exp(2.5 * np.linspace(0, 1, 25)) - 1) / (np.exp(2.5) - 1)
    p.grid(WORK / "lifted/mesh", x, np.linspace(0, h, 41))
    s = HEAD.format(sim=sim(T / n, n), body="  Body Force = 1\n", n=3, act="1 2 3", sigma=BRUG, us=0.02, diff=1e-6,
                    hin=2, vel="", nl=8)
    s += "Body Force 1\n  Flow BodyForce 2 = Variable Gas Fraction\n    Real MATC \"%g*tx\"\nEnd\n" % G
    s += FLOW + SCAL.format(n=4) + p.VTU.format(n=5, name="res")
    wall = "  Velocity 1 = Real 0\n  Velocity 2 = Real 0\n"
    s += bc(1, [4], "  Potential = Real 0\n  Gas Electrons = Real 2\n" + wall) + bc(
        2, [2], "  Potential = Real %g\n" % volt + wall) + bc(3, [1], wall) + bc(
        4, [3], "  Velocity 2 = Real 0\n  Gas Outflow = Logical True\n")
    s += "Boundary Condition 5\n  Target Nodes(1) = %d\n  Pressure = Real 0\nEnd\n" % (25 * 41)
    p.run(WORK / "lifted", s)
    r = p.read_line(WORK / "lifted", "scal")
    made, lost = r["res: gas made"] * T / n, r["res: gas lost"] * T / n
    vol = r["res: gas volume"]
    return {"defect": float(abs(made.sum() - lost.sum() - vol[-1]) / made.sum()), "time": r["time"], "vol": vol,
            "made": r["res: gas made"], "lost": r["res: gas lost"], "field": p.read_vtu(WORK / "lifted", "res"),
            "current": r["res: gas made"] * 2 * F / VM, "ohmic": SIG * volt / w * h}


def void(a, sigma):
    """Uniform void: total current from the reaction loads."""
    p.grid(WORK / "void/mesh", np.linspace(0, 10e-3, 5), np.linspace(0, 20e-3, 9))
    s = HEAD.format(sim=STEADY, body="  Initial Condition = 1\n", n=1, act="1", sigma=sigma, us=0, diff=1e-6, hin=0,
                    vel="", nl=1).replace("Solver 2\n", "Solver 2\n  Exec Solver = Never\n").replace(
                        "Active Solvers(1) = 1", "Active Solvers(2) = 1 2")
    s += "Initial Condition 1\n  Gas Fraction = Real %g\nEnd\n" % a
    s += p.SAVELINE.format(n=3, when="After Simulation", name="line", extra="")
    s += bc(1, [1], "  Potential = Real 0\n  Save Line = Logical True\n") + bc(2, [3], "  Potential = Real 1\n")
    p.run(WORK / "void", s)
    return 1.0 / abs(p.read_line(WORK / "void", "line")["potential loads"].sum())


def clear(h, us, factor=1.0):
    """Time until half of a uniform gas content has left through the free surface."""
    n, dt = 160, h / us / 400
    p.grid(WORK / "clear/mesh", np.linspace(0, 1e-3, 2), np.linspace(0, h, n + 1))
    s = HEAD.format(sim=sim(dt, 440, 2), body="  Initial Condition = 1\n", n=2, act="1 2", sigma=SIG, us=us * factor,
                    diff=0, hin=0, vel="", nl=1).replace("Solver 1\n", "Solver 1\n  Exec Solver = Never\n")
    s += "Initial Condition 1\n  Gas Fraction = Real 0.05\nEnd\n" + SCAL.format(n=3)
    s += bc(1, [3], "  Gas Outflow = Logical True\n")
    p.run(WORK / "clear", s)
    r = p.read_line(WORK / "clear", "scal")
    t = np.r_[0, r["time"]]
    v = np.r_[1.0, r["res: gas volume"] / (0.05 * 1e-3 * h)]
    return float(np.interp(-0.5, -v, t)), t, v, float(np.interp(-0.05, -v, t))


def cup(inverted, T=4.0, n=200):
    """Cavity 4 mm wide and 6 mm deep in a bath of 12 by 14 mm, gas from its inside."""
    s1 = -1 if inverted else 1
    name = "inverted" if inverted else "upright"
    x, y = np.linspace(0, 12, 49), np.linspace(0, 14, 57)

    def wall(a, b):
        b = b if s1 > 0 else 14 - b
        return 3 < a < 9 and 3 < b < 10 and not (4 < a < 8 and b > 4)

    def side(a, b):
        q = b if s1 > 0 else 14 - b
        if 3.9 < a < 8.1 and 3.9 < q < 10 - 1e-9:
            return 1                                         # inside of the cup
        return 3 if b > 14 - 1e-9 else 2
    p.cells(WORK / name / "mesh", x, y, lambda a, b: not wall(a, b), side)
    f = WORK / name / "mesh/mesh.nodes"
    d = np.loadtxt(f)
    f.write_text("".join("%d -1 %.17g %.17g 0\n" % (r[0], r[2] * 1e-3, r[3] * 1e-3) for r in d))
    s = HEAD.format(sim=sim(T / n, n), body="", n=2, act="1 2", sigma=SIG, us=0.03, diff=2e-6, hin=1, vel="",
                    nl=20).replace("Solver 1\n", "Solver 1\n  Exec Solver = Never\n")
    s += SCAL.format(n=3) + p.VTU.format(n=4, name="res")
    s += bc(1, [1], "  Gas Flux = Real 2.0e-4\n") + bc(2, [3], "  Gas Outflow = Logical True\n")
    p.run(WORK / name, s)
    r = p.read_line(WORK / name, "scal")
    v = p.read_vtu(WORK / name, "res")
    return {"trap": float(r["res: gas trap area"][-1]), "vol": r["res: gas volume"], "time": r["time"], "field": v}


def still():
    """Uniform void in a closed box: buoyancy is balanced by pressure alone."""
    p.grid(WORK / "still/mesh", np.linspace(0, 10e-3, 11), np.linspace(0, 10e-3, 11))
    s = HEAD.format(sim=STEADY, body="  Initial Condition = 1\n  Body Force = 1\n", n=3, act="1 2 3", sigma=SIG, us=0,
                    diff=1e-6, hin=0, vel="", nl=1).replace("Solver 1\n", "Solver 1\n  Exec Solver = Never\n").replace(
                        "Solver 2\n", "Solver 2\n  Exec Solver = Never\n")
    s += "Initial Condition 1\n  Gas Fraction = Real 0.1\nEnd\n"
    s += "Body Force 1\n  Flow BodyForce 2 = Variable Gas Fraction\n    Real MATC \"%g*tx\"\nEnd\n" % G
    s += FLOW + p.VTU.format(n=4, name="res")
    s += bc(1, [1, 2, 3, 4], "  Velocity 1 = Real 0\n  Velocity 2 = Real 0\n")
    s = s.replace("Linear System Direct Method = UMFPack\nEnd\nSolver 4", "Linear System Direct Method = UMFPack\nEnd\nSolver 4")
    s += "Boundary Condition 2\n  Target Nodes(1) = 1\n  Pressure = Real 0\nEnd\n"
    p.run(WORK / "still", s)
    r = p.read_vtu(WORK / "still", "res")
    return float(np.abs(r["velocity"]).max()), float(np.ptp(r["pressure"]) / (RHO * G * 0.1 * 10e-3) - 1)


def main() -> int:
    e1 = abs(closed())
    lift = lifted()
    a = np.array([0.0, 0.1, 0.2, 0.3, 0.4])
    Rv = np.array([void(v, BRUG) for v in a])
    ex = 20e-3 / (SIG * (1 - a) ** 1.5 * 10e-3)
    e3 = float(np.abs(Rv / ex - 1).max())
    c3 = float(np.abs(np.array([void(v, "%g*1" % SIG) for v in a]) / ex - 1).max())
    cl = {(h, us): clear(h, us) for h, us in ((0.02, 0.02), (0.05, 0.02), (0.1, 0.02), (0.05, 0.01), (0.05, 0.05))}
    e4 = max(max(abs(t[0] / (h / us / 2) - 1), abs(t[3] / (0.95 * h / us) - 1)) for (h, us), t in cl.items())
    c4 = abs(clear(0.05, 0.02, 0.5)[0] / (0.05 / 0.02 / 2) - 1)
    inv, up = cup(True), cup(False)
    ratio = float(inv["vol"][-1] / up["vol"][-1])
    v6, p6 = still()
    print("closed %.1e, open %.1e, void %.1e (control %.2f), clearance %.1e (control %.2f)" % (
        e1, lift["defect"], e3, c3, e4, c4))
    print("trap area per depth [mm]: inverted %.2f, upright %.2f, gas ratio %.1f" % (
        1e3 * inv["trap"], 1e3 * up["trap"], ratio))
    print("still box: velocity %.1e m/s, pressure error %.1e" % (v6, p6))
    vel = lift["field"]["velocity"]
    print("gas curtain: top velocity %.3f m/s, current %.1f to %.1f A/m, without gas %.1f" % (
        vel[:, 1].max(), lift["current"][0], lift["current"][-1], lift["ohmic"]))
    gates = {"1 closed cell: Faraday volume, 1e-8": e1 < 1e-8, "2 open cell with flow: gas balance, 1e-6": lift["defect"] < 1e-6,
             "3 uniform void: Bruggeman resistance, 1e-8": e3 < 1e-8, "4 clearance time, 1 %": e4 < 0.01,
             "5 inverted cup traps, upright does not": inv["trap"] > 0 and up["trap"] == 0 and ratio >= 10,
             "6 uniform void drives no flow": v6 < 1e-6, "control: constant conductivity fails gate 3": c3 > 1e-8,
             "control: half the slip velocity fails gate 4": c4 > 0.01}
    (HERE / "results.json").write_text(json.dumps({
        "closed_error": e1, "open_defect": lift["defect"], "void_error": e3, "void_control": c3, "clearance_error": e4,
        "clearance_control": c4, "trap_mm": [1e3 * inv["trap"], 1e3 * up["trap"]], "gas_ratio": ratio, "still_velocity": v6,
        "curtain": {"top_velocity": float(vel[:, 1].max()), "current_start": float(lift["current"][0]),
                    "current_end": float(lift["current"][-1])}, "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    figure(lift, cl, inv, up)
    return p.report(gates)


def figure(lift, cl, inv, up):
    f, ax = plt.subplots(1, 4, figsize=(15, 4.6), constrained_layout=True, width_ratios=(1, 1.4, 1.1, 1.1))
    for a, v, t, hi in ((ax[0], lift["field"], "Vertical cathode (left)", 0.3), (ax[2], inv["field"], "Cup upside down", 1.0),
                        (ax[3], up["field"], "Cup upright", 1.0)):
        q = quads(v)
        T = Triangulation(1e3 * v["points"][:, 0], 1e3 * v["points"][:, 1], np.vstack([q[:, :3], q[:, [0, 2, 3]]]))
        m = a.tripcolor(T, np.clip(v["gas fraction"], 0, hi), cmap="Blues", vmin=0, vmax=hi, shading="gouraud")
        a.set(aspect="equal", title=t, xlabel="x [mm]", ylabel="y [mm]")
        f.colorbar(m, ax=a, shrink=0.7, label="gas fraction")
        k = v.get("gas trap")
        if k is not None and a is not ax[0]:
            s = k > 0.5
            a.plot(1e3 * v["points"][s, 0], 1e3 * v["points"][s, 1], "s", color="#d1495b", ms=3, label="gas trap")
            a.set_facecolor("#b9793a")
            if s.any():
                a.legend(fontsize=8, loc="lower left")
    v = lift["field"]
    s = slice(None, None, 7)
    ax[0].quiver(1e3 * v["points"][s, 0], 1e3 * v["points"][s, 1], v["velocity"][s, 0], v["velocity"][s, 1],
                 color="#d1495b", scale=1.2, width=0.008)
    for ((h, us), (_, t, y, _)), c in zip(cl.items(), ("#00798c", "#d1495b", "#edae49", "#777777", "#30638e")):
        ax[1].plot(t * us / h, y, color=c, lw=1.5, label="H %.0f mm, us %.0f mm/s" % (1e3 * h, 1e3 * us))
    ax[1].plot([0, 1, 1.1], [1, 0, 0], "k:", label="1 - us t/H")
    ax[1].set(xlabel="time x slip velocity / height", ylabel="gas left", title="Clearing a column")
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=0.3)
    f.savefig(HERE / "figure.png", dpi=120)
    plt.close(f)


def quads(v):
    """Cells with four corners, the boundary lines of the vtu file are left out."""
    o = v["offsets"].astype(int)
    c = v["connectivity"].astype(int)
    s = np.r_[0, o[:-1]]
    return np.array([c[a:b] for a, b in zip(s, o) if b - a == 4])


if __name__ == "__main__":
    sys.exit(main())
