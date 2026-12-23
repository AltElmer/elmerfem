"""Film on an electrode: a state variable on the surface, coupled to the kinetics.

GATES, fixed before the first run
  1 flat plate, steady film with growth a j and removal k d, Butler-Volmer kinetics
    and the ohmic drop of the electrolyte: current density within 1e-6 (relative) of
    the root of the one scalar equation, at 13 voltages
  2 growth in time at constant current: second order in the time step (1.9 to 2.1)
  3 convection, diffusion and removal on a circle, manufactured solution: second
    order in the mesh size (at least 1.9)
  4 without film: the same current density as StatCurrentSolve with the same
    kinetics written as a nonlinear boundary condition, 1e-8 (relative)
  5 the kinetics given by the user as expressions instead of the built-in law: 1e-10
CONTROL, must fail gate 1: film resistance zero

All coefficients are assumed. They show the method, not a material.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import brentq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pocrun as p  # noqa: E402

WORK = HERE / "work"
SIG, L = 15.0, 5e-3                     # S/m, gap [m]
J0, B, UEQ, JL = 5.0, 12.0, 0.3, 2500.0 # A/m2, 1/V, V, A/m2
ALPHA, K, RHO = 2e-12, 0.05, 6e4        # growth [m/s per A/m2], removal [1/s], ohm m

BASE = """Check Keywords Warn
Header
  Mesh DB "." "{mesh}"
End
Simulation
  Max Output Level = 5
  Coordinate System = Cartesian 2D
{sim}End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Body 2
  Name = "surface"
  Equation = 2
  Material = 2
{ic}End
Equation 1
  Active Solvers(1) = {pot}
End
Equation 2
  Active Solvers(1) = 1
End
Material 1
  Electric Conductivity = Real %g
End
""" % SIG

FILM = """Solver 1
  Equation = "Film"
  Procedure = "SurfaceFilm" "SurfaceFilmSolver"
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
  Steady State Convergence Tolerance = 1.0e-12
{extra}End
"""
POT = """Solver 2
  Equation = "Potential"
  Procedure = "StatCurrentSolve" "StatCurrentSolver"
  Variable = "Potential"
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
  Steady State Convergence Tolerance = 1.0e-12
{extra}End
"""
STEADY = "  Simulation Type = Steady\n  Steady State Max Iterations = 60\n  Steady State Min Iterations = 3\n"
KIN = ("  Exchange Current Density = Real %g\n  Anodic Slope = Real %g\n  Cathodic Slope = Real %g\n"
       "  Equilibrium Potential = Real %g\n  Limiting Current Density = Real %g\n" % (J0, B, B, UEQ, JL))
USER = ("  Equilibrium Potential = Real %g\n  Limiting Current Density = Real %g\n"
        "  Kinetic Current = Variable Film Overpotential\n    Real MATC \"%g*(exp(%g*tx)-exp(-%g*tx))\"\n"
        "  Kinetic Current Derivative = Variable Film Overpotential\n"
        "    Real MATC \"%g*%g*(exp(%g*tx)+exp(-%g*tx))\"\n" % (UEQ, JL, J0, B, B, J0, B, B, B))


def law(eta):
    f = 2 * J0 * np.sinh(B * eta)
    return f / (1 + f / JL)


def exact(U, rho):
    """eta + rho d j + j L/sigma = U - Ueq with d = a j/k, in closed form for d."""
    return law(brentq(lambda e: e + rho * ALPHA / K * law(e) ** 2 + law(e) * L / SIG - (U - UEQ),
                      0.0, U - UEQ, xtol=1e-16, rtol=1e-15))


def flat(U, rho=RHO, kin=KIN) -> dict:
    p.grid(WORK / "flat", np.linspace(0, 1e-3, 3), np.linspace(0, L, 9))
    s = BASE.format(mesh="flat", sim=STEADY, ic="", pot=2) + FILM.format(
        extra="  Nonlinear System Relaxation Factor = 0.5\n") + POT.format(extra="")
    s += ("Material 2\n  Metal Potential = Real %.17g\n%s  Film Resistance = Variable Film Thickness\n"
          "    Real MATC \"%g*tx\"\n  Film Generation = Variable Film Current Density\n"
          "    Real MATC \"%g*tx\"\n  Film Removal Rate = Real %g\nEnd\n" % (U, kin, rho, ALPHA, K))
    s += ("Boundary Condition 1\n  Target Boundaries(1) = 1\n  Body Id = 2\n  Save Line = Logical True\n"
          "  External Conductivity = Equals \"Film Conductance\"\n  Current Density = Equals \"Film Current Load\"\n"
          "End\nBoundary Condition 2\n  Target Boundaries(1) = 3\n  Potential = Real 0\nEnd\n")
    s += p.SAVELINE.format(n=3, when="After Simulation", name="line", extra="")
    log = p.run(WORK, s)
    r = p.read_line(WORK, "line")
    return {"j": r["film current density"], "d": r["film thickness"],
            "it": sum("SurfaceFilmSolver: Solving the film" in x for x in log.splitlines())}


def plain(U) -> float:
    """The same kinetics without this module: a nonlinear boundary condition."""
    p.grid(WORK / "flat", np.linspace(0, 1e-3, 3), np.linspace(0, L, 9))
    s = BASE.format(mesh="flat", sim="  Simulation Type = Steady\n  Steady State Max Iterations = 1\n", ic="", pot=2)
    s = s.replace("Active Solvers(1) = 1", "Active Solvers(1) = 3").replace("Equation = 2\n  Material = 2", "Equation = 1")
    s += POT.format(extra="  Calculate Loads = Logical True\n  Nonlinear System Max Iterations = 400\n"
                          "  Nonlinear System Relaxation Factor = 0.2\n"
                          "  Nonlinear System Convergence Tolerance = 1.0e-14\n")
    f = "%g*(exp(%g*(%.17g-tx))-exp(-%g*(%.17g-tx)))" % (J0, B, U - UEQ, B, U - UEQ)
    s += ("Boundary Condition 1\n  Target Boundaries(1) = 1\n  Save Line = Logical True\n"
          "  Current Density = Variable Potential\n    Real MATC \"%s/(1+%s/%g)\"\nEnd\n"
          "Boundary Condition 2\n  Target Boundaries(1) = 3\n  Potential = Real 0\nEnd\n" % (f, f, JL))
    s += p.SAVELINE.format(n=1, when="After Simulation", name="line", extra="")
    p.run(WORK, s)
    r = p.read_line(WORK, "line")
    return float(np.mean(r["potential"]) * SIG / L)


def in_time(n) -> float:
    """d' = a j - k d with j fixed. Error at t = 40 s."""
    p.grid(WORK / "flat", np.linspace(0, 1e-3, 3), np.linspace(0, L, 3))
    T, j = 40.0, 1000.0
    s = BASE.format(mesh="flat", pot=2, ic="", sim=(
        "  Simulation Type = Transient\n  Timestepping Method = Implicit Euler\n  Timestepping Method = Crank-Nicolson\n"
        "  Timestep Sizes = %.17g\n  Timestep Intervals = %d\n  Output Intervals = 0\n"
        "  Steady State Max Iterations = 1\n" % (T / n, n)).replace("  Timestepping Method = Implicit Euler\n", ""))
    s += FILM.format(extra="") + POT.format(extra="")
    s += ("Material 2\n  Metal Potential = Real 1\n%s  Film Generation = Real %g\n  Film Removal Rate = Real %g\nEnd\n"
          % (KIN, ALPHA * j, K))
    s += ("Boundary Condition 1\n  Target Boundaries(1) = 1\n  Body Id = 2\n  Save Line = Logical True\nEnd\n"
          "Boundary Condition 2\n  Target Boundaries(1) = 3\n  Potential = Real 0\nEnd\n")
    s += p.SAVELINE.format(n=3, when="After Simulation", name="line", extra="")
    p.run(WORK, s)
    ex = ALPHA * j / K * (1 - np.exp(-K * T))
    return float(np.abs(p.read_line(WORK, "line")["film thickness"] / ex - 1).max())


def circle(n, D=1.0, k=2.0, u=3.0, m=2) -> float:
    """d = 1 + cos(m t) on a circle of radius 1, tangential velocity u."""
    p.grid(WORK / "ring", np.linspace(0, 2 * np.pi, n + 1), [1.0, 1.2],
           place=lambda t, r: (r * np.cos(-t), r * np.sin(-t)), periodic=True)
    s = BASE.format(mesh="ring", sim="  Simulation Type = Steady\n  Steady State Max Iterations = 1\n", ic="", pot=2)
    s += FILM.format(extra="") + POT.format(extra="")
    src = "%g*(1+cos(%d*a))+%g*%d*%d*cos(%d*a)-%g*%d*sin(%d*a)" % (k, m, D, m, m, m, u, m, m)
    s += ("Material 2\n  Metal Potential = Real 1\n%s  Film Diffusivity = Real %g\n  Film Removal Rate = Real %g\n"
          "  Film Generation = Variable Coordinate 1, Coordinate 2\n    Real MATC \"a=atan2(tx(1),tx(0));%s\"\n"
          "  Film Velocity 1 = Variable Coordinate 1, Coordinate 2\n    Real MATC \"-%g*tx(1)/sqrt(tx(0)^2+tx(1)^2)\"\n"
          "  Film Velocity 2 = Variable Coordinate 1, Coordinate 2\n    Real MATC \"%g*tx(0)/sqrt(tx(0)^2+tx(1)^2)\"\nEnd\n"
          % (KIN, D, k, src, u, u))
    s += ("Boundary Condition 1\n  Target Boundaries(1) = 1\n  Body Id = 2\n  Save Line = Logical True\nEnd\n"
          "Boundary Condition 2\n  Target Boundaries(1) = 3\n  Potential = Real 0\nEnd\n")
    s += p.SAVELINE.format(n=3, when="After Simulation", name="line", extra="")
    p.run(WORK, s)
    r = p.read_line(WORK, "line")
    a = np.arctan2(r["coordinate 2"], r["coordinate 1"])
    return float(np.sqrt(np.mean((r["film thickness"] - 1 - np.cos(m * a)) ** 2)))


def main() -> int:
    U = np.linspace(0.5, 3.5, 13)
    num = [flat(u) for u in U]
    ex = np.array([exact(u, RHO) for u in U])
    e1 = max(float(np.abs(n["j"] / x - 1).max()) for n, x in zip(num, ex))
    ctrl = [flat(u, rho=0.0) for u in U[::4]]
    ec = max(float(np.abs(n["j"] / x - 1).max()) for n, x in zip(ctrl, ex[::4]))
    e4 = max(abs(plain(u) / float(np.mean(n["j"])) - 1) for u, n in zip(U[::4], ctrl))
    e5 = max(float(np.abs(flat(u, kin=USER)["j"] / n["j"] - 1).max()) for u, n in zip(U[::4], num[::4]))
    nt = np.array([10, 20, 40, 80])
    et = np.array([in_time(n) for n in nt])
    nh = np.array([24, 48, 96, 192])
    eh = np.array([circle(n) for n in nh])
    ot, oh = p.order(1 / nt, et), p.order(1 / nh, eh)
    print("steady film %.1e, control %.1e, no film against plain %.1e, user law %.1e" % (e1, ec, e4, e5))
    print("time %s order %.3f, circle %s order %.3f" % (et, ot, eh, oh))
    print("coupled iterations", [n["it"] for n in num])
    gates = {"1 steady film against the scalar root, 1e-6": e1 < 1e-6, "2 second order in time": 1.9 <= ot <= 2.1,
             "3 second order on the circle": oh >= 1.9, "4 no film: same as the plain nonlinear condition, 1e-8": e4 < 1e-8,
             "5 user law equals the built-in law, 1e-10": e5 < 1e-10, "control: no resistance fails gate 1": ec > 1e-6}
    (HERE / "results.json").write_text(json.dumps({
        "steady_error": e1, "control_error": ec, "plain_error": e4, "user_law_error": e5, "time_error": et.tolist(),
        "time_order": ot, "circle_error": eh.tolist(), "circle_order": oh, "voltage": U.tolist(),
        "current": [float(np.mean(n["j"])) for n in num], "thickness": [float(np.mean(n["d"])) for n in num],
        "iterations": [n["it"] for n in num], "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    f, a = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
    uu = np.linspace(UEQ + 1e-3, 3.6, 200)
    a[0].plot(uu, [exact(u, 0.0) for u in uu], color="#777777", label="no film, scalar equation")
    a[0].plot(uu, [exact(u, RHO) for u in uu], color="#00798c", label="with film, scalar equation")
    a[0].plot(U, [np.mean(n["j"]) for n in num], "o", color="#00798c", ms=5, label="Elmer")
    a[0].plot(U[::4], [np.mean(n["j"]) for n in ctrl], "o", color="#777777", ms=5)
    a[0].set(xlabel="metal potential [V]", ylabel="current density [A/m$^2$]", title="Current against voltage")
    a[1].plot(U, [1e6 * np.mean(n["d"]) for n in num], "o-", color="#d1495b", ms=4)
    a[1].set(xlabel="metal potential [V]", ylabel="film thickness [um]", title="Steady film thickness")
    a[2].loglog(1 / nt, et, "o-", color="#edae49", label="time step, order %.2f" % ot)
    a[2].loglog(1 / nh, eh, "s-", color="#00798c", label="mesh on the circle, order %.2f" % oh)
    a[2].set(xlabel="1/number of steps or elements", ylabel="error", title="Convergence")
    for x in a:
        x.grid(alpha=0.3)
    a[0].legend(fontsize=8)
    a[2].legend(fontsize=8)
    f.savefig(HERE / "figure.png", dpi=120)
    return p.report(gates)


if __name__ == "__main__":
    sys.exit(main())
