# Diffusion current of several ions in StatCurrentSolve

When the salts in an electrolyte are not mixed evenly, ions that diffuse at different speeds carry a current. `StatCurrentSolve` now adds this current, `-F SUM z_i D_i grad(c_i)`, to its equation and to the computed volume current. It is switched on with `Diffusion Current Species` and reads the same material properties as `AdvectionDiffusion`.

```
ctest -R "StatCurrentDiffusionCurrent"
```

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| Manufactured solution with three ions | potential error 6e-18 V of 1.04e-4 V, vectorized and plain assembly | pass |
| Control: the same case with the term switched off misses that solution | test `StatCurrentDiffusionCurrentOff` | misses it, as it must |
| Neighbouring tests unchanged (StatCurrent, AdvectionDiffusion, heat control, TopoOpt) | 21 of 21 pass | pass |

**Not shown:** the term stops with an error together with current or power control, adaptive meshing and the legacy assembly. The concentrations are prescribed in the test, not solved.
