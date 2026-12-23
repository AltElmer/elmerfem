# Current density on electrodes that agrees with the loads

`Calculate Loads` gives the exact total current, but as nodal integrals. Divided by nodal weights they become a density, except where two electrodes share an edge: there one load holds the current of both. `BoundaryFluxDensity.F90` gives every electrode its own density. It takes the gradient of the potential on each boundary and adds one continuous correction, the smallest one that returns the loads exactly. It works for any scalar equation of the diffusion type, also for the heat flux.

```
python poc/boundary-current-density/run.py
ctest -R "BoundaryFluxDensityCorner|StatCurrentVecAxiFlux|StatCurrentQuadraticFlux"
```

Set `ELMERSOLVER` to the solver, or have it on the path. Python needs numpy, scipy and matplotlib.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 Integral of the density equals the loads within 1e-12: 2D, 3D, axisymmetry, linear and quadratic | 3e-16 | pass |
| 2 Square and cube, all sides electrodes, exact solution: density converges with order 1 or better | 1.5 linear, 2.0 quadratic, 1.4 cube | pass |
| 3 Current of every single side converges with order 1.8 or better | 2.0, 3.1, 1.95 | pass |
| 4 Coaxial cylinders in axisymmetry: total within 0.1 %, both assemblies | 0.034 % | pass, after the first fix below |
| Control: one continuous density from the loads alone | order 0.5 | fails, as it must |
| Control: loads divided by weights (`Calculate Boundary Fluxes`) | order 0.5, single sides order 1.0 | fails, as it must |

![Results](figure.png)

## Two errors found and fixed on the way

Both are in `StatCurrentSolve` and in `StatElecSolve`.

- **Axisymmetry.** The vectorized assembly left out the factor 2 pi that the boundary terms and the plain assembly have. With a given current density or a transfer condition the potential was wrong by that factor, and all loads were too small by 84 %. The vectorized assembly is chosen by itself when Elmer runs with several threads. The existing test has fixed potentials only, where the factor drops out. New test: `StatCurrentVecAxiFlux`.
- **Quadratic triangles.** The nodal `Volume Current` was averaged with the integral of the basis function as weight. That integral is zero at the corners of a six-node triangle, so the field was zero there. New test: `StatCurrentQuadraticFlux`.

**Not shown:** the solver stops in parallel runs. The coefficient has to be a scalar. A boundary with a given flux next to a chosen one has to be chosen too.
