# Potential and species in one Newton iteration

`NernstPlanckSolve.F90` solves the electrolyte potential, N species (diffusion, migration, convection) and Butler-Volmer electrodes in one matrix. The voltage is the input and the current is the result. A current limit of the power supply can be set: the voltage is then lowered until the limit is met. One ion can be left out and follows from electroneutrality.

```
python poc/coupled-electrolyte/run.py
ctest -R NernstPlanck
```

Set `ELMERSOLVER` to the solver, or have it on the path. Python needs numpy, scipy and matplotlib.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 Binary salt between two electrodes of the same metal: current within 0.1 % of the closed form, 9 voltages up to 98 % of the limiting current | 0.004 % | pass |
| 1 Second order in the mesh size (at least 1.9) | 1.99 | pass |
| 2 Agrees with separate solves where these converge, 1e-8 | below 1e-8 | pass |
| 3 Converges where separate solves fail | 4 to 8 Newton iterations at all voltages | pass |
| 4 Current limit met within 1e-8, voltage within 0.1 % | 4.6e-11 and 3e-6 | pass |
| 5 Block-preconditioned Krylov solve equals the direct solve, 1e-7 | 3.6e-10 | pass |
| Control: no migration | off by 37 % | fails, as it must |

Iterations against the fraction of the limiting current:

| | 5 % | 20 % | 40 % | 60 % | 85 % | 96 % |
|---|---|---|---|---|---|---|
| One Newton iteration | 4 | 4 | 5 | 5 | 6 | 8 |
| Separate solves | 51 | 86 | fails | fails | fails | fails |
| Separate, species relaxed by 0.5 | | | | 83 | fails | fails |
| Separate, species relaxed by 0.05 | | | | 909 | 1089 | fails |

![Results](figure.png)

**Good to know.** The salt content is not fixed by the steady equations of this cell. The script therefore takes a few very long implicit time steps, which keep it. A loose Krylov tolerance then shows up as a drift of the salt: 1e-10 gave an error of 3e-5 in the current, 1e-12 gave 4e-10.

**Not shown:** more than one species in a test, flow in a test, 3D, parallel runs. The block preconditioner was tried on one small case. It shows that the route works, not that it is fast.
