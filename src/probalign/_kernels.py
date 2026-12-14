"""Optional compiled implementations of the same float64 recurrences."""

import ctypes as ct
import os

import numpy as np

_dna = np.ctypeslib.ndpointer(dtype=np.int8, ndim=1, flags="C_CONTIGUOUS")
_doubles = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
_int = ct.POINTER(ct.c_int)
_path = os.environ.get("PROBALIGN_KERNELS")
library = ct.CDLL(_path) if _path else None

if library:
    library.forward.argtypes = [_dna, ct.c_int, _doubles, ct.c_int, ct.c_int, ct.c_int,
                                _doubles, ct.c_double]
    library.forward.restype = ct.c_double
    library.ungapped.argtypes = [
        _dna, ct.c_int, _doubles, ct.c_int, ct.c_int, ct.c_int, ct.c_int,
        ct.c_double, ct.c_double, ct.c_double, ct.c_double, ct.c_int, _int, _int,
    ]
    library.ungapped.restype = ct.c_int
    library.extend_with_budget.argtypes = [
        _dna, ct.c_int, _doubles, ct.c_int, ct.c_int, ct.c_int, ct.c_int,
        _doubles, ct.c_double, ct.c_double, ct.c_int64, ct.POINTER(ct.c_int64), _int, _int,
        ct.POINTER(ct.c_double), ct.POINTER(ct.c_char),
    ]
    library.extend_with_budget.restype = ct.c_int
