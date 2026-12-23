# Gas in an electrolytic cell

`GasFraction.F90` solves the volume fraction of bubbles with a slip velocity (drift-flux form). The gas made on an electrode follows from Faraday's law and the reaction loads of the potential solver, so it matches the current exactly. Buoyancy (`Flow BodyForce`) and the lower conductivity (Bruggeman) are expressions of the variable `Gas Fraction` and need no code. A trap map marks where gas collects under a surface.

```
python poc/gas-evolution/run.py      # a few minutes, most of it the case with flow
ctest -R GasFraction
```

Set `ELMERSOLVER` to the solver, or have it on the path. Python needs numpy, scipy and matplotlib.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 Closed cell: gas equals I Vm t/(z F) within 1e-8 | 4e-15 | pass |
| 2 Open cell with the flow it drives: gas balance within 1e-6 | 1.3e-10 | pass |
| 3 Uniform void: resistance as Bruggeman within 1e-8 | 2.8e-12 | pass |
| 4 Clearing a column: 50 % and 95 % gone at the time given by height and slip velocity, 1 % | 0.002 % | pass |
| 5 Cup that makes gas inside, after 4 s: traps upside down, not upright, 10 times more gas | trap over the full 4 mm, none upright, 14.8 times | pass |
| 6 Uniform void in a closed box drives no flow (1e-6 m/s) | 2.5e-15 m/s | pass |
| Control: constant conductivity in gate 3 | off by up to 54 % | fails, as it must |
| Control: half the slip velocity in gate 4 | off by a factor 2 | fails, as it must |

![Results](figure.png)

**Good to know.** The factor in gate 5 grows with time, because the upside-down cup keeps filling. The trap map first missed the full pocket, because it looked at the hindered slip velocity, which is zero there. It now uses the slip of a single bubble. In the pocket the fraction can rise above 1 at walls that still make gas: the model does not switch off an electrode that is covered.

**Not shown:** bubble size and coalescence, bubble coverage of the electrode, turbulence, comparison with measurements. Slip velocity, dispersion and hindrance are assumed.
