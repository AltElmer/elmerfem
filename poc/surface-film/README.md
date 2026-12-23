# Film on an electrode surface

`SurfaceFilm.F90` keeps a state variable on a boundary, for example the thickness of a resistive film, without a volume mesh. The film grows, is removed, spreads and moves along the surface. It adds a resistance to the electrode reaction. Growth, removal, resistance and kinetics are ordinary keywords: a constant, a table, an expression or a user function of any field.

The potential solver sees the reaction linearised at each step, through its existing keywords `External Conductivity` and `Current Density`.

```
python poc/surface-film/run.py
ctest -R SurfaceFilm
```

Set `ELMERSOLVER` to the solver, or have it on the path. Python needs numpy, scipy and matplotlib.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 Steady film on a flat plate: current within 1e-6 of the root of one scalar equation, 13 voltages | 2.0e-12 | pass |
| 2 Second order in the time step (1.9 to 2.1) | 1.95 | pass |
| 3 Convection, diffusion and removal on a circle, second order in the mesh size (at least 1.9) | 1.95 | pass |
| 4 Without film: same current as `StatCurrentSolve` with a nonlinear boundary condition, 1e-8 | 2.2e-12 | pass |
| 5 Kinetics given by the user as expressions equal the built-in law, 1e-10 | identical | pass |
| Control: film resistance zero in gate 1 | off by a factor 3.5 | fails, as it must |

![Results](figure.png)

**Good to know.** With a thick film the update of the thickness flips between two values. `Nonlinear System Relaxation Factor = 0.5` in the film solver cures it, gate 1 failed without it. It then takes 13 to 38 coupled iterations.

**Not shown:** parallel runs, a film on a moving surface, films that break down. All coefficients are assumed. They show the method, not a material.
