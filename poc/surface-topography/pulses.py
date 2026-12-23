"""Pulsed voltage: every cycle resolved against cycle averaging.

The film on the anode follows the pulses (seconds), the shape follows the charge
(minutes). Averaging solves a few cycles in full and lets the surface move M times as
far in each of them ("Recession Load Factor" = M). The first cycles, in which the
film settles, run with M = 1.

GATES, fixed before the first run, M = 14
  1 charge, mean depth and loss of height of the waviness within 1 % of the resolved run
  2 at most a quarter of the time steps
  3 the difference gets smaller with smaller M
CONTROL, must fail gate 1: constant voltage with the same time mean

The voltage is given, the current is a result. All coefficients are assumed.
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
KV = 55.845e-3 / (2 * 96485.33212 * 7870.0)
S, H, LAM, A0 = 5.0, 0.1e-3, 0.2e-3, 8e-6
UON, UOFF, DUTY, NS = 2.0, 0.32, 0.4, 15       # V, V, part of the cycle, steps per cycle of 1 s
NC, N0 = 120, 8                               # all cycles, settling cycles

SIF = """Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 3
  Coordinate System = Cartesian 2D
  Simulation Type = Transient
  Timestepping Method = BDF
  BDF Order = 1
  Timestep Sizes = Real {dt}
  Timestep Intervals = {n}
  Output Intervals = 0
  Steady State Max Iterations = 30
  Steady State Min Iterations = 3
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
  Initial Condition = 1
End
Body 2
  Name = "anode surface"
  Equation = 2
  Material = 2
End
Equation 1
  Active Solvers(3) = 2 3 4
End
Equation 2
  Active Solvers(1) = 1
End
Initial Condition 1
  Potential = Real {start:g}
End
Material 1
  Electric Conductivity = Real {s}
  Youngs Modulus = Real 1
  Poisson Ratio = Real 0.3
End
Material 2
  Metal Potential = Variable Time
    Real MATC "{volt}"
  Equilibrium Potential = Real 0.3
  Exchange Current Density = Real 50
  Anodic Slope = Real 12
  Cathodic Slope = Real 12
  Film Resistance = Variable Film Thickness
    Real MATC "60*tx"
  Film Generation = Variable Film Current Density
    Real MATC "5.0e-11*tx"
  Film Removal Rate = Real 0.8
End
Solver 1
  Equation = "Film"
  Procedure = "SurfaceFilm" "SurfaceFilmSolver"
  Nonlinear System Relaxation Factor = 0.7
  Steady State Convergence Tolerance = 1.0e-5
{lin}End
Solver 2
  Equation = "Potential"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "Potential"
  Steady State Convergence Tolerance = 1.0e-6
  Calculate Loads = Logical True
{lin}End
Solver 3
  Equation = "Recession"
  Procedure = "SurfaceRecession" "SurfaceRecession"
  Recession End Of Step = Logical True
  Recession Load Factor = Variable Time
    Real MATC "{fac}"
End
Solver 4
  Equation = "Mesh Update"
  Procedure = "MeshSolve" "MeshSolver"
  Variable = Mesh Update
  Variable DOFs = 2
  Steady State Convergence Tolerance = 1.0e-5
{lin}End
Solver 5
  Exec Solver = After Timestep
  Equation = "Scalars"
  Procedure = "SaveData" "SaveScalars"
  Filename = "scal.dat"
  Variable 1 = Time
  Variable 2 = Recession 2
  Operator 2 = min
  Variable 3 = Recession 2
  Operator 3 = max
  Variable 4 = Film Thickness
  Operator 4 = max
End
{vtu}
Boundary Condition 1
  Target Boundaries(1) = 1
  Body Id = 2
  External Conductivity = Equals "Film Conductance"
  Current Density = Equals "Film Current Load"
  Recession Coefficient = Real {K:.17g}
  Mesh Update 1 = Equals Recession 1
  Mesh Update 2 = Equals Recession 2
End
Boundary Condition 2
  Target Boundaries(1) = 3
  Potential = Real 0
  Mesh Update 1 = Real 0
  Mesh Update 2 = Real 0
End
Boundary Condition 3
  Target Boundaries(2) = 2 4
  Recession Fixed 1 = Logical True
  Mesh Update 1 = Real 0
End
"""


def case(name, M=1, steady=False) -> dict:
    nx = 10
    w, k = WORK / ("pulse_" + name), 2 * np.pi / LAM
    x = np.linspace(0, LAM / 2, nx + 1)
    p.grid(w / "mesh", x, np.linspace(0, 1, 13), place=lambda a, b: (a, A0 * np.cos(k * a) * (1 - b) + H * b))
    cyc = NC if M == 1 else N0 + (NC - N0) // M
    dt = 1.0 / NS
    # the middle of the time step decides whether the voltage is on
    t = "(tx-%.10g)" % (0.5 * dt)
    volt = "%g" % (DUTY * UON + (1 - DUTY) * UOFF) if steady else \
        "%g+%g*((%s-floor(%s))<%g)" % (UOFF, UON - UOFF, t, t, DUTY)
    log = p.run(w, SIF.format(dt=dt, n=cyc * NS, s=S, start=0.6 if steady else 1.7, K=KV, volt=volt, fac="1+%g*(%s>%d)" % (M - 1, t, N0),
                        lin="  Linear System Solver = Direct\n  Linear System Direct Method = UMFPack\n", vtu=p.VTU.format(n=6, name="res")))
    r = p.read_line(w, "scal")
    y = p.read_vtu(w, "res")["points"][:nx + 1]
    ys = np.interp(x, y[:, 0], y[:, 1])
    c = np.r_[0.5, np.ones(nx - 1), 0.5] / nx
    a = 2 * float(np.sum(c * ys * np.cos(k * x)))
    q = r["res: recession charge"]
    tt = r["time"]
    real = np.where(tt <= N0, tt, N0 + (tt - N0) * M)
    return {"M": M, "open": log.count("Coupled system did not converge"), "steps": cyc * NS, "charge": float(q[-1]), "depth": -float(np.sum(c * ys)), "loss": A0 - a,
            "time": tt, "real": real, "q": q, "film": r[[v for v in r if v.startswith("max: film")][0]],
            "current": np.diff(np.r_[0, q]) / dt / np.where(tt > N0 + 0.5 * dt, M, 1) / (LAM / 2)}


def main() -> int:
    todo = [("full", 1, False), ("M7", 7, False), ("M14", 14, False), ("M28", 28, False), ("mean", 1, True)]
    with ThreadPoolExecutor(5) as ex:
        r = list(ex.map(lambda a: case(*a), todo))
    ref = r[0]
    e = [[q[k] / ref[k] - 1 for k in ("charge", "depth", "loss")] for q in r[1:]]
    big = [max(abs(v) for v in q) for q in e]
    print("resolved: charge %.4g C/m, depth %.2f um, height %.2f -> %.2f um" % (ref["charge"], 1e6 * ref["depth"], 1e6 * A0, 1e6 * (A0 - ref["loss"])))
    print("time steps that did not converge:", [q["open"] for q in r])
    for (n, *_), q, s in zip(todo[1:], e, r[1:]):
        print("%-5s %5d steps, charge %+.2e, depth %+.2e, loss of height %+.2e" % (n, s["steps"], *q))
    gates = {"1 charge, depth and height, M = 14, 1 %": big[1] < 0.01, "2 at most a quarter of the steps": r[2]["steps"] <= ref["steps"] / 4,
             "every time step converged (added)": sum(q["open"] for q in r) == 0, "3 smaller M is closer": big[0] < big[1] < big[2], "control: constant mean voltage fails gate 1": big[3] > 0.01}
    (HERE / "pulses.json").write_text(json.dumps({"steps": [q["steps"] for q in r], "difference": dict(zip([t[0] for t in todo[1:]], e)),
        "resolved": {k: ref[k] for k in ("charge", "depth", "loss")}, "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    f, ax = plt.subplots(1, 3, figsize=(14, 3.8), constrained_layout=True)
    m = ref["time"] <= 5
    ax[0].plot(ref["time"][m], 1e-4 * ref["current"][m], color="#d1495b", label="current density")
    ax[0].set(xlabel="time [s]", ylabel="mean current density [A/cm2]", title="First five pulses at given voltage")
    b = ax[0].twinx()
    b.plot(ref["time"][m], 1e6 * ref["film"][m], color="#30638e", label="film")
    b.set_ylabel("film thickness [um]", color="#30638e")
    for q, c, n in ((ref, "#777777", "every cycle"), (r[2], "#d1495b", "averaged, M = 14"), (r[4], "#edae49", "constant mean voltage")):
        ax[1].plot(q["real"], q["q"], "o" if q is r[2] else "-", ms=2.5, color=c, label="%s, %d steps" % (n, q["steps"]))
    ax[1].set(xlabel="process time [s]", ylabel="charge [C/m]", title="Charge")
    ax[1].legend(fontsize=8)
    ax[2].loglog([7, 14, 28], [100 * v for v in big[:3]], "o-", color="#d1495b", label="averaged")
    ax[2].axhline(100 * big[3], color="#edae49", label="constant mean voltage")
    ax[2].axhline(1, color="#777777", lw=0.8, label="gate")
    ax[2].set_xticks([7, 14, 28], ["7", "14", "28"])
    ax[2].minorticks_off()
    ax[2].set(xlabel="cycles per computed cycle M", ylabel="largest difference [%]", title="Charge, depth and height against every cycle")
    ax[2].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
    f.savefig(HERE / "pulses.png", dpi=120)
    return p.report(gates)


if __name__ == "__main__":
    sys.exit(main())
