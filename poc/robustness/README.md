# Small faults and switches

Four changes, each with a test in `fem/tests` that fails without it, and two points that turned out not to need a change.

```
ctest -R "VtuAsciiDigits|GlobalAbortNotConverged|EmptyArrayKeyword|ZeroRhsLoads"
python poc/robustness/wall_law_start.py
```

| Item | What was wrong | Change | Without the change |
|---|---|---|---|
| Numbers in ASCII `.vtu` files | 7 decimals, always. A small variation on a large value is lost | `Ascii Output Digits = Integer` (1 to 16) in the solver or in the Simulation section. The default stays 7 | the test finds 3.3333333E-001 where it needs 3.3333333333333331E-001 |
| Runs that do not converge end with exit code 0 | the switches are separate and off by default. `Global Abort Not Converged` existed, but the nonlinear and the coupled iteration did not look at it | `Global Abort Not Converged = True` in the Simulation section now holds for the linear, nonlinear, coupled and steady state iterations. A switch in the solver goes first. Without it nothing changes | both unconverged cases end with exit code 0 |
| `Active Solvers(0) =` crashes now and then | after an empty array the reader checks the rest of the line from a position that was never set | the position is set. The same for real arrays | 4 of 8 runs ended with an error. Compiled with `-finit-integer=-77777` it fails, and with the change it passes |
| Nodal loads after the voltage is switched off | with a right-hand side of zero the solver returns without a solve, and `... Loads` keeps the values of the solve before. A pulsed electrode would keep dissolving during the pause | the loads are computed there as well | the test finds 0.25 where it needs 0 |

`Coupled System Abort Not Converged = True` now also holds for a steady state that is not reached (more than one iteration allowed). Before, only transient runs looked at it. A solver with one nonlinear iteration is not an error under the global switch.

**No change needed**

- `KE Cmu` in the k-epsilon branch of `MaterialModels.F90`: the test was inverted, so a value from the user was replaced by 0.09. The current source has it right (commit 5c6a1c29f of 9 September 2026). Older builds still have the fault.
- Start value in `SOLVE_UFRIC` (`Walls.F90`): the viscosity is missing, so the unit is wrong. It does no harm. In 400000 random cases both start values give the same friction velocity within 3e-9. The correct one needs 5.3 iterations on average instead of 8.8. No test can fail on this, so the source is as it was.

Two more faults were found on the way. They are fixed on `poc/boundary-current-density`: the factor 2 pi in the vectorised axisymmetric assembly of `StatCurrentSolve` and `StatElecSolve`, and nodal fluxes of zero at the corners of quadratic triangles.
