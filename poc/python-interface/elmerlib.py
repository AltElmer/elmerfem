"""Elmer in the memory of Python: load a case once, then set numbers, solve, read fields.

    import elmerlib
    e = elmerlib.Elmer("case.sif")                          # reads the case and the mesh
    e.set("Boundary Condition", 1, "Potential", 2.0)
    e.solve()
    j = e.field("Potential Loads")                          # values in the order of the nodes

Needs ElmerLibrary (.dll or .so) next to the solver modules of Elmer and numpy. The
folder of Elmer comes from ELMER_HOME, or from the arguments. An error inside Elmer
ends the Python process as well, and there is one case per process.
"""
from __future__ import annotations

import ctypes as C
import os
import sys
from pathlib import Path

import numpy as np


def _find(name: str, folders) -> Path:
    for d in folders:
        for ext in (".dll", ".so", ".dylib"):
            if (Path(d) / (name + ext)).exists():
                return Path(d) / (name + ext)
    raise FileNotFoundError("%s not found in %s, set ELMER_HOME" % (name, ", ".join(map(str, folders))))


def _library(folders) -> C.CDLL:
    home = os.environ.get("ELMER_HOME")
    folders = list(folders or [])
    if home:
        folders += [Path(home) / a for a in ("share/elmersolver/lib", "lib/elmersolver", "bin", "lib")]
    if sys.platform == "win32":
        # Elmer itself looks for its solver modules on the PATH
        os.environ["PATH"] = os.pathsep.join(map(str, folders)) + os.pathsep + os.environ["PATH"]
    path = str(_find("ElmerLibrary", folders))
    lib = C.CDLL(path, winmode=0) if sys.platform == "win32" else C.CDLL(path)      # 0: the PATH counts
    lib.elmer_set_real.argtypes = [C.c_char_p, C.c_int, C.c_char_p, C.c_double]
    return lib


class Elmer:
    def __init__(self, sif: str, folders=None):
        self.lib = _library(folders)
        self._ok(self.lib.elmer_load(str(sif).encode()), "load", sif)

    @staticmethod
    def _ok(info: int, what: str, name="") -> None:
        if info:
            raise KeyError("Elmer: cannot %s %s (%d)" % (what, name, info))

    def set(self, section: str, number: int, keyword: str, value: float) -> None:
        """New constant value for a keyword that the case already has."""
        self._ok(self.lib.elmer_set_real(section.encode(), number, keyword.encode(), float(value)), "set", keyword)

    def solve(self) -> None:
        self._ok(self.lib.elmer_solve(), "solve")

    def field(self, name: str) -> np.ndarray:
        """Copy of a nodal field in the order of the nodes, NaN where it does not exist."""
        v, p = C.POINTER(C.c_double)(), C.POINTER(C.c_int)()
        n, m, d = C.c_int(), C.c_int(), C.c_int()
        self._ok(self.lib.elmer_variable(name.encode(), C.byref(v), C.byref(p), C.byref(n), C.byref(m), C.byref(d)), "find", name)
        a = np.ctypeslib.as_array(v, (n.value,)).reshape(-1, d.value)
        if m.value:
            k = np.ctypeslib.as_array(p, (m.value,))
            out = np.full((m.value, d.value), np.nan)
            out[k > 0] = a[k[k > 0] - 1]
        else:
            out = a.copy()
        return out[:, 0] if d.value == 1 else out

    def nodes(self) -> list:
        """Coordinates x, y, z. These are views: writing to them moves the mesh."""
        q = [C.POINTER(C.c_double)() for _ in range(3)]
        n = C.c_int()
        self._ok(self.lib.elmer_nodes(*[C.byref(a) for a in q], C.byref(n)), "read", "nodes")
        return [np.ctypeslib.as_array(a, (n.value,)) for a in q]

    def scalar(self, keyword: str) -> float:
        v = C.c_double()
        self._ok(self.lib.elmer_scalar(keyword.encode(), C.byref(v)), "find", keyword)
        return v.value

    def close(self) -> None:
        self._ok(self.lib.elmer_unload(), "unload")
