# Surface topography: height map, pulses, and a rough patch inside a cell model

Three small cases for a surface that dissolves. They use `SurfaceRecession` from `poc/receding-anode` and `SurfaceFilm` from `poc/surface-film`, and otherwise only solvers that Elmer already has (`StatCurrentSolve`, `MeshSolve`, `Mesh2MeshSolver`). The surface is synthetic, and all coefficients are assumed. The voltage is given and the current is a result.

```
python poc/surface-topography/levelling.py     (about 5 minutes, most of it for two 3D runs)
python poc/surface-topography/pulses.py        (about 2 minutes)
python poc/surface-topography/patch.py         (about 1 minute)
```

Set `ELMERSOLVER` to the solver, or have it on the path. Python needs numpy, scipy and matplotlib.

## Levelling of a sine and of a height map

A height map (129 by 129 points, 0.4 mm by 0.4 mm) becomes the bottom of a 3D mesh of bricks. The four sides have no flux, so a measured map does not need to be periodic.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 One sine, 3 wavelengths, with and without reaction resistance: decay within 1 % of linear theory | 0.1 to 0.6 % | pass |
| 1 Second order in the mesh size (at least 1.9) | 1.98 to 1.99 | pass |
| 2 The mesh has the heights of the map | equal | pass |
| 3 Every cosine mode of the map (Sq 1.0 um) decays as linear theory says, within 3 % | up to 22 % off | **fails** |
| 3 The same map 20 times lower (added afterwards) | up to 2.9 % off | pass |
| 4 Volume equals the Faraday charge, 0.1 % | 1.5e-7 | pass |
| Control: theory without the reaction resistance | 72 % off | fails, as it must |

Gate 3 fails because linear theory treats each wave alone. At Sq 1 um and 21 um removed, the waves already act on each other, and this shows in the small ones. With the map 20 times lower the difference almost goes away, so the solver is not the cause. In the 1 um run Sa falls from 0.82 to 0.67 um and Sq from 1.01 to 0.83 um.

![Levelling](levelling.png)

## Pulses with cycle averaging

The film follows the pulses in seconds, the shape follows the charge in minutes. A few cycles are solved in full, and in each of them the surface moves M times as far (`Recession Load Factor`). The first 8 of 120 cycles run with M = 1, because the film still settles.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 M = 14: charge, depth and loss of height within 1 % of the run with every cycle | 0.3, 0.3 and 0.8 % | pass |
| 2 At most a quarter of the time steps | 240 against 1800 | pass |
| 3 Smaller M is closer | 0.4, 0.8, 1.6 % for M = 7, 14, 28 | pass |
| Control: constant voltage with the same mean | 26 % off | fails, as it must |

Each time step must be iterated until it converges (up to about 20 passes just after the voltage is switched on). With a fixed number of 3 passes the first pulses were wrong by a factor of 20, and the comparison of the two runs did not show it, because both had the same error.

![Pulses](pulses.png)

## A rough patch that takes its boundary values from the cell

One Elmer run holds two meshes: the cell of 40 mm with a smooth anode, and a patch of 1 mm by 0.4 mm with the roughness in the mesh. `Mesh2MeshSolver` writes the potential of the cell on the edges of the patch. The reference has the roughness in the mesh of the whole cell.

| Gate, fixed in advance, middle half of the patch | Measured | Result |
|---|---|---|
| 1 Current density at every node within 1 % | 0.33 % | pass |
| 2 Mean current density within 0.5 % | 0.22 % | pass |
| 3 At most a third of the nodes | 11787 against 63468 | pass |
| Control: the patch gets the mean current density of the anode | 33 % off | fails, as it must |
| Control: smooth cell without a patch | 15 % off | fails, as it must |

The first run failed gate 2 with 0.65 %. The mesh of the reference was too coarse at the edge of the cathode; it is finer now. Near the sides the patch is up to 7 % off, because the potential there comes from a smooth anode, so use only the middle.

`Mesh Enforce Local Copy = False` is needed in the transfer solver. Without it the solver loads its own copy of the cell mesh, which does not have the potential, and Elmer stops with a memory error.

![Patch](patch.png)

**Not shown:** a measured surface, 3D patches, a patch that changes the cell, parallel runs, remeshing after large motion, gas and flow at the scale of the roughness. A comparison with an experiment is also missing.
