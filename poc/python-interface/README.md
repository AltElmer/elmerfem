# Python interface: Elmer in the memory of Python

A small C interface (`ElmerLibrary.F90`) and a Python class (`elmerlib.py`). The case and the mesh are read once. After that Python sets numbers, solves and reads fields straight from the memory of Elmer. The solver itself needed no change: `ElmerSolver` already has a mode to load a case and a mode to solve it.

```python
import elmerlib
e = elmerlib.Elmer("case.sif")
e.set("Boundary Condition", 1, "External Potential", 2.5)
e.solve()
loads = e.field("Potential Loads")      # in the order of the nodes
```

```
python poc/python-interface/run.py
```

Set `ELMER_HOME` to the installation of Elmer, or `ELMER_FOLDERS` to a list of folders with the solver modules and libraries (tested with a build tree). Set `ELMERSOLVER` for the runs with files. Python needs numpy, scipy and matplotlib.

| Gate, fixed in advance | Measured | Result |
|---|---|---|
| 1 Potential field and current of 12 settings equal the runs with files, 1e-10 | 1.2e-14 and 1.8e-14 | pass |
| 2 No file is written or changed while solving | none | pass |
| 3 At least 5 times less time per setting | 1.9 times (0.6 s against 1.2 s) | **fails** |
| 3 The same for a linear case with one iteration (added afterwards) | 11 times (42 ms against 472 ms) | pass |
| Control: a new value is set but not solved for | off by a factor of 2 | fails, as it must |

Gate 3 fails because this case needs about 12 iterations per setting, and these take the same time either way. Only the start of the solver and the reading and writing of files are saved, a few tenths of a second. So the interface pays off for small cases and for many settings, not for one large case. The times were measured on a busy computer and differ by up to 30 % between runs.

![Results](figure.png)

**Good to know.** `set` only accepts a keyword that the case already has, so that a typing error does not pass unseen. The comparison needs `Ascii Output Digits = 16` for the files of the ordinary runs, because 7 decimals would hide any difference below 1e-8. An error inside Elmer ends the Python process.

The first figure of the current against the voltage showed the current of the solve before at 0 V. The cause was in Elmer: it did not compute the nodal loads when the right-hand side is zero. This is fixed on `poc/robustness`, which this branch contains.

**Not shown:** parallel runs, more than one case per process, time-dependent cases, keywords that are not a constant number, setting the case itself from memory.
