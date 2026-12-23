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
| 2 Agrees with separate solves where these converge, 1e-8 | 1.7e-9 | pass |
| 3 Converges where separate solves fail | 4 to 8 Newton iterations at all voltages | pass |
| 4 Current limit met within 1e-8, voltage within 0.1 % | 4.6e-11 and 3e-6 | pass |
| 5 Block-preconditioned Krylov solve equals the direct solve, 1e-7 | 3.6e-10 | pass |
| Control: no migration | off by 37 % | fails, as it must |

Iterations in the first time step against the fraction of the limiting current. "No" means not converged after 10000 iterations:

| | 5 % | 20 % | 40 % | 60 % | 85 % | 96 % | 98 % |
|---|---|---|---|---|---|---|---|
| One Newton iteration | 4 | 4 | 5 | 5 | 6 | 8 | 8 |
| Separate solves, not relaxed | 51 | 86 | 449 | no | no | no | no |
| Separate, species relaxed by 0.5 | | | 72 | 83 | no | no | no |
| Separate, species relaxed by 0.05 | | | 886 | 909 | 1089 | no | no |
| Separate, species relaxed by 0.01 | | | 4304 | 4398 | 5179 | 6424 | no |

So separate solves can come close to the limiting current, but they need a smaller relaxation factor and more iterations the closer they get. The first version of this table used a limit of 400 iterations without relaxation and wrongly called 40 % a failure.

![Results](figure.png)

**Good to know.** The salt content is not fixed by the steady equations of this cell. The script therefore takes a few very long implicit time steps, which keep it. A loose Krylov tolerance then shows up as a drift of the salt: 1e-10 gave an error of 3e-5 in the current, 1e-12 gave 4e-10.

**Not shown:** more than one species in a test, flow in a test, 3D, parallel runs. The block preconditioner was tried on one small case. It shows that the route works, not that it is fast.
