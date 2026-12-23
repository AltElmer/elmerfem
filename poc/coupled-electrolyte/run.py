"""Potential and species in one Newton iteration, with Butler-Volmer electrodes.

GATES, fixed before the first run
  1 binary salt between two electrodes of the same metal, only the cation reacts:
    current within 0.1 % of the closed-form answer at 9 voltages up to 98 % of the
    limiting current, and second order in the mesh size (at least 1.9)
  2 where an iteration between separate solves converges, both agree within 1e-8
  3 the Newton iteration also converges where that iteration fails
  4 current limit: at a voltage that asks for more, the current equals the limit
    within 1e-8 and the electrode potential equals the closed form within 0.1 %
  5 a block-preconditioned Krylov solve gives the direct result within 1e-7
CONTROL, must fail gate 1: no migration (ion charge zero, conductivity unchanged)

The iteration between separate solves uses the same discrete equations: first the
potential with the species fixed, then the species with the potential and the
electrode current fixed, as two Elmer solvers would do it. The salt content is not
fixed by the steady equations, so five very long implicit time steps lead to the
steady state: they keep it exactly. A separate solve fails when it has not converged
after 10000 iterations. An earlier limit of 400 was too low and called slow runs failures.
Coefficients are generic, near those of a 0.1 molar salt in water.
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
F, RG, T = 96485.33212, 8.314462618, 298.15
FRT = F / (RG * T)
DP, DM, C0, L = 0.72e-9, 1.065e-9, 100.0, 1e-3     # m2/s, m2/s, mol/m3, m
J0, B = 5.0, FRT                                    # A/m2 at C0; slopes n F (1-a)/RT with n=2, a=1/2
JLIM = 2 * 2 * F * DP * 2 * C0 / L                  # (z+/|z-| + 1) = 2, dc/dx = 2 c0/L, n = 2

SIF = """Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 7
  Coordinate System = Cartesian 2D
  Simulation Type = Transient
  Timestepping Method = BDF
  BDF Order = 1
  Timestep Sizes = Real 1.0e4
  Timestep Intervals = 5
  Output Intervals = 0
  Steady State Max Iterations = 1
End
Constants
  Faraday Constant = Real 96485.33212
  Gas Constant = Real 8.314462618
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
  Initial Condition = 1
End
Equation 1
  Active Solvers(1) = 1
End
Initial Condition 1
  Electrolyte Potential = Real {phi0}
  Concentration = Real {c0}
End
Material 1
  Species 1 Diffusivity = Real {dp}
  Species 1 Charge = Real {z}
{counter}End
Solver 1
  Equation = "Electrolyte"
  Procedure = "NernstPlanckSolve" "NernstPlanckSolver"
  Number Of Species = Integer 1
  Newton Potential Step = Real 0.05
  Newton Tolerance = Real 1.0e-9
  Newton Max Iterations = Integer {maxit}
{lin}{extra}End
{save}Boundary Condition 1
  Target Boundaries(1) = 4
  Name = "anode"
  Save Line = Logical True
  Electrode Potential = Real {u}
{kin}{cap}End
Boundary Condition 2
  Target Boundaries(1) = 2
  Name = "cathode"
  Save Line = Logical True
  Electrode Potential = Real 0
{kin}End
"""
KIN = """  Equilibrium Potential = Real 0
  Exchange Current Density = Real %.17g
  Anodic Slope = Real %.17g
  Cathodic Slope = Real %.17g
  Reaction Electrons = Real 2
  Species 1 Stoichiometry = Real 1
  Kinetic Species = Integer 1
  Reference Concentration = Real %g
  Cathodic Reaction Order = Real 1
""" % (J0, B, B, C0)
COUNTER = "  Counter Ion Diffusivity = Real %g\n  Counter Ion Charge = Real -2\n" % DM
DIRECT = "  Linear System Solver = Direct\n  Linear System Direct Method = UMFPack\n"


def volts(j):
    """Closed form of the voltage for a current density. The anion does not react:
    c- follows Boltzmann, the cation flux is -2 D+ dc/dx, so c is linear with mean C0.
    One kinetic equation at each electrode closes it."""
    d = j / (2 * F * 2 * DP) * L                      # c(anode) - c(cathode)
    ca, cc = C0 + d / 2, C0 - d / 2

    def eta(jj, c):                                   # from jj/J0 = exp(B e) - c/C0 exp(-B e)
        r = jj / J0
        q = np.sqrt(r * r + 4 * c / C0)
        return np.log((r + q) / 2 if r >= 0 else 2 * c / C0 / (q - r)) / B
    # z- = -2: phi rises with ln c / 2 for the anion at rest
    return eta(j, ca) - eta(-j, cc) + np.log(ca / cc) / (2 * FRT)


def exact(U):
    top = JLIM * (1 - 1e-12)
    return top if volts(top) < U else brentq(lambda j: volts(j) - U, 0, top, xtol=1e-12, rtol=1e-14)


def voltage(frac):
    """Voltage for a fraction of the limiting current."""
    return volts(frac * JLIM)

def solve(U, n=80, lin=DIRECT, extra="", cap=None, z=2, counter=COUNTER, phi0=None, maxit=200, check=True,
          name="case", ny=1) -> dict:
    x = 0.5 * L * (1 - np.cos(np.pi * np.linspace(0, 1, n + 1)))
    p.grid(WORK / name / "mesh", x, np.linspace(0, L * ny / 40, ny + 1))
    save = p.SAVELINE.format(n=2, when="After Simulation", name="line", extra="") + (
        "Solver 3\n  Exec Solver = After Timestep\n  Equation = \"Scalars\"\n  Procedure = \"SaveData\" \"SaveScalars\"\n"
        "  Filename = \"scal.dat\"\nEnd\n")
    s = SIF.format(phi0="%.17g" % (U / 2 if phi0 is None else phi0), c0=C0, dp=DP, z=z, counter=counter, maxit=maxit,
                   lin=lin, extra=extra, save=save, u="%.17g" % U, kin=KIN,
                   cap="  Current Cap = Real %.17g\n" % cap if cap else "")
    log = p.run(WORK / name, s, check=check)
    if "ELMER SOLVER FINISHED" not in log:
        return {"ok": False, "log": log}
    r = p.read_line(WORK / name, "scal")
    h = L * ny / 40
    return {"ok": True, "j": float(r["res: electrode current 1"][-1] / h), "jc": float(r["res: electrode current 2"][-1] / h),
            "it": int(r["res: newton iterations"][0]), "shift": float(r.get("res: capped voltage shift", [0.0])[-1]),
            "log": log}


def segregated(U, relax=1.0, maxit=10000) -> dict:
    return solve(U, extra="  Segregated Iteration = Logical True\n  Segregated Relaxation Factor = Real %g\n" % relax,
                 name="seg", check=False, maxit=maxit)


def main() -> int:
    frac = np.array([0.05, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92, 0.96, 0.98])
    U = np.array([voltage(f) for f in frac])
    ex = np.array([exact(u) for u in U])
    num = [solve(u) for u in U]
    e1 = float(max(abs(n["j"] / x - 1) for n, x in zip(num, ex)))
    balance = max(abs(n["j"] + n["jc"]) / n["j"] for n in num)
    nh = np.array([10, 20, 40, 80])
    eh = np.array([abs(solve(U[4], n=k)["j"] / ex[4] - 1) for k in nh])
    od = p.order(1.0 / nh, eh)
    # control: same bulk conductivity, but the ion does not move in the field
    sb = F * FRT * (4 * DP + 4 * DM) * C0
    cu = [solve(u, z=0, counter="  Background Conductivity = Real %.17g\n" % sb, check=False) for u in U[:5]]
    c1 = float(max(abs(n["j"] / x - 1) if n["ok"] else np.inf for n, x in zip(cu, ex)))
    print("closed form %.1e, order %.2f, anode + cathode %.1e, control %.2f" % (e1, od, balance, c1), flush=True)
    seg = [segregated(u) for u in U]
    print("Newton iterations   ", [n["it"] for n in num])
    print("separate iterations ", [s["it"] if s["ok"] else "fails" for s in seg], flush=True)
    some = [2, 3, 5, 7, 8]
    rel = {w: [segregated(U[i], w) for i in some] for w in (0.5, 0.05, 0.01)}
    e2 = [abs(s["j"] / n["j"] - 1) for s, n in zip(seg, num) if s["ok"]]
    e2 += [abs(s["j"] / num[i]["j"] - 1) for q in rel.values() for s, i in zip(q, some) if s["ok"]]
    for w, q in rel.items():
        print("relaxed %.2f, at %s" % (w, frac[some]), [s["it"] if s["ok"] else "fails" for s in q], flush=True)
    cap = 0.5 * JLIM * L / 40
    lim = solve(U[6], cap=cap)
    e4 = abs(lim["j"] * L / 40 / cap - 1)
    e4u = abs((U[6] + lim["shift"]) / voltage(0.5) - 1)
    print("current limit: current %.1e, voltage %.1e" % (e4, e4u), flush=True)
    lin = ("  Linear System Solver = Iterative\n  Linear System Iterative Method = GCR\n  Linear System GCR Restart = 100\n"
           "  Linear System Max Iterations = 400\n  Linear System Convergence Tolerance = 1.0e-12\n"
           "  Linear System Residual Output = 0\n  Linear System Block Mode = Logical True\n  Block Gauss-Seidel = Logical True\n"
           "  Block Preconditioner = Logical True\n  Block Structure(2) = Integer 1 2\n"
           "  block 11: Linear System Solver = Direct\n  block 11: Linear System Direct Method = UMFPack\n"
           "  block 22: Linear System Solver = Direct\n  block 22: Linear System Direct Method = UMFPack\n")
    blk = solve(U[4], lin=lin, name="block", ny=4, check=False)
    ref = solve(U[4], name="blockref", ny=4)
    e5 = abs(blk["j"] / ref["j"] - 1) if blk["ok"] else np.inf
    print("block preconditioning %.1e" % e5)
    gates = {"1 closed form, 0.1 %": e1 < 1e-3, "1 second order": od >= 1.9, "2 separate solves agree, 1e-8": bool(e2) and max(e2) < 1e-8,
             "3 Newton converges where they fail": any(not s["ok"] for s in seg) and all(n["ok"] for n in num),
             "4 current limit": e4 < 1e-8 and e4u < 1e-3, "5 block preconditioning, 1e-7": e5 < 1e-7,
             "control: no migration fails gate 1": c1 > 1e-3}
    (HERE / "results.json").write_text(json.dumps({
        "fraction": frac.tolist(), "voltage": U.tolist(), "exact": ex.tolist(), "current": [n["j"] for n in num],
        "newton": [n["it"] for n in num], "separate": [s["it"] if s["ok"] else None for s in seg], "relaxed": {
            str(w): dict(zip(map(str, frac[some]), [s["it"] if s["ok"] else None for s in q])) for w, q in rel.items()},
        "closed_form_error": e1,
        "mesh_error": eh.tolist(), "order": od, "separate_error": max(e2) if e2 else None, "cap_error": [e4, e4u],
        "block_error": e5, "control": c1, "gates": {k: bool(v) for k, v in gates.items()}}, indent=1))
    f, a = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
    uu = np.linspace(1e-3, U[-1] * 1.05, 200)
    a[0].plot(uu, [exact(u) / JLIM for u in uu], color="#00798c", label="closed form")
    a[0].plot(U, [n["j"] / JLIM for n in num], "o", color="#00798c", label="Newton")
    a[0].plot(U[:5], [n["j"] / JLIM if n["ok"] else np.nan for n in cu], "x", color="#d1495b", label="control, no migration")
    a[0].set(xlabel="voltage [V]", ylabel="current / limiting current", title="Current against voltage")
    a[1].plot(frac, [n["it"] for n in num], "o-", color="#00798c", label="one Newton iteration")
    a[1].plot(frac, [s["it"] if s["ok"] else np.nan for s in seg], "s-", color="#edae49", label="separate solves")
    for (w, q), m in zip(rel.items(), "^vD"):
        a[1].plot(frac[some], [s["it"] if s["ok"] else np.nan for s in q], m, color="#777777",
                  label="separate, relaxed by %g" % w)
    bad = [f_ for f_, s in zip(frac, seg) if not s["ok"]]
    a[1].plot(bad, [10000] * len(bad), "x", color="#d1495b", label="separate, not relaxed: fails")
    a[1].set(xlabel="current / limiting current", ylabel="iterations", yscale="log", ylim=(3, 3e6), title="Iterations")
    a[2].loglog(L / nh * 1e6, eh, "o-", color="#00798c", label="order %.2f" % od)
    a[2].set(xlabel="mean element size [um]", ylabel="relative error of the current", title="Mesh convergence")
    for x in a:
        x.grid(alpha=0.3)
        x.legend(fontsize=8)
    f.savefig(HERE / "figure.png", dpi=120)
    return p.report(gates)


if __name__ == "__main__":
    sys.exit(main())
