"""Start value of the wall law iteration (SOLVE_UFRIC in Walls.F90): does it matter?

The Newton iteration for the friction velocity starts from sqrt( U / (d rho) ). That has
the wrong unit: the viscosity is missing, the wall stress is mu U / d. This script copies
the wall law and the iteration, and runs both start values for 400000 random cases.
"""
import numpy as np

np.seterr(all="ignore")
r, n = np.random.default_rng(1), 400000
rho, mu = 10 ** r.uniform(-1, 4, n), 10 ** r.uniform(-6, 1, n)         # kg/m3, Pa s
d, U = 10 ** r.uniform(-7, 0, n), 10 ** r.uniform(-6, 2.5, n)          # m, m/s


def law(u, y):
    return u / 0.41 * np.log(1 + 0.4 * y) + 7.8 * u * (1 - np.exp(-y / 11) - y / 11 * np.exp(-0.33 * y)) - U


def slope(y):
    return (np.log(1 + 0.4 * y) / 0.41 + 0.4 / 0.41 * y / (1 + 0.4 * y) + 7.8 * (1 - np.exp(-y / 11) - y / 11 * np.exp(-0.33 * y))
            + 7.8 * y / 11 * (np.exp(-y / 11) - np.exp(-0.33 * y) + 0.33 * y * np.exp(-0.33 * y)))


out = []
for name, first in (("as it is", np.sqrt(U / d / rho)), ("with the viscosity", np.sqrt(mu * U / d / rho))):
    u, steps, open_ = first.copy(), np.zeros(n), np.ones(n, bool)
    for _ in range(100):
        y = rho * u * d / mu
        f = law(u, y)
        steps[open_] += 1
        u = np.where(open_, u - f / slope(y), u)
        open_ &= np.abs(f) > 1e-14 + 1e-13 * U
    res = np.abs(law(u, rho * u * d / mu)) / U
    out.append(u)
    print("%-20s not solved to 1e-9: %d, iterations: mean %.1f, largest %d" % (name, (~(res < 1e-9)).sum(), steps.mean(), steps.max()))
print("largest difference of the friction velocity: %.1e" % np.max(np.abs(out[0] / out[1] - 1)))
