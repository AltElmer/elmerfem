# Anode that dissolves in a channel with flow, heat, gas and a surface film

`SurfaceRecession.F90` moves a boundary with the current through it. The displacement of a node comes from its nodal load, so the volume that is removed equals the charge times M/(n F rho) on any mesh. `MeshSolve` moves the mesh. The voltage is given and the current is a result.

The full case joins seven solvers in each time step: surface film with its kinetics, potential, gas from the cathode, flow, heat, recession and mesh. The conductivity depends on the gas fraction and the temperature. The branch contains the two solvers of `poc/surface-film` and `poc/gas-evolution`.

```
python poc/receding-anode/run.py      (about 2 minutes, 4 runs at a time)
ctest -R SurfaceRecession
```

Set `ELMERSOLVER` to the solver, or have it on the path. Python needs numpy, scipy and matplotlib.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 Volume gained by the electrolyte equals the charge times M/(n F rho), 0.1 % | 5e-9 to 1.2e-8 with time steps of 20 to 80 s | pass |
| 1 The difference falls with order 1 or better in the time step | 0.98 with the first version of the solver | just fails |
| 2 Flat anode: gap against g^2 = g0^2 + 2 K sigma U t, 0.1 % | 0.011 %, first order | pass |
| 3 Heat carried out by the liquid equals the electric power, 1 % | 0.045 % | pass |
| 4 The hump on the anode gets lower in every step | 0.400 to 0.325 mm in 800 s | pass |
| Control: the current of the first step is kept | gap off by 0.5 % | fails gate 2, as it must |

The first version took the area of the anode at the end of each time step. The volume was then off by 1.9e-4, 9.9e-5 and 5.0e-5 for steps of 80, 40 and 20 s. This changed the solver: it now takes the mean of the start and the end of the step. That is exact for straight edges in 2D, and the rest is the tolerance of the iterations within the step. It no longer depends on the step, so the order gate has no meaning for it. The first version is still there as `Recession Area At End = True`.

![Results](figure.png)

**Good to know.** The potential needs a sensible start value. From zero, the kinetics on the anode start without current and only double in each time step.

**Not shown:** 3D, parallel runs, remeshing after large motion, bubbles that stick to the wall, a comparison with an experiment. All coefficients are assumed. The gas has no buoyancy force on the liquid here.
