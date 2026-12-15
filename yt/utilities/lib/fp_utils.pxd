"""
Shareable definitions for common fp/int Cython utilities



"""


cimport cython
cimport numpy as np


cdef inline np.int64_t imax(np.int64_t i0, np.int64_t i1) noexcept nogil:
    if i0 > i1: return i0
    return i1

cdef inline np.float64_t fmax(np.float64_t f0, np.float64_t f1) noexcept nogil:
    if f0 > f1: return f0
    return f1

cdef inline np.int64_t imin(np.int64_t i0, np.int64_t i1) noexcept nogil:
    if i0 < i1: return i0
    return i1

cdef inline np.float64_t fmin(np.float64_t f0, np.float64_t f1) noexcept nogil:
    if f0 < f1: return f0
    return f1

cdef inline np.float64_t fabs(np.float64_t f0) noexcept nogil:
    if f0 < 0.0: return -f0
    return f0

cdef inline np.int64_t iclip(np.int64_t i, np.int64_t a, np.int64_t b) noexcept nogil:
    if i < a: return a
    if i > b: return b
    return i

cdef inline np.int64_t i64clip(np.int64_t i, np.int64_t a, np.int64_t b) noexcept nogil:
    if i < a: return a
    if i > b: return b
    return i

cdef inline np.float64_t fclip(np.float64_t f,
                      np.float64_t a, np.float64_t b) noexcept nogil:
    return fmin(fmax(f, a), b)

cdef inline np.int64_t i64max(np.int64_t i0, np.int64_t i1) noexcept nogil:
    if i0 > i1: return i0
    return i1

cdef inline np.int64_t i64min(np.int64_t i0, np.int64_t i1) noexcept nogil:
    if i0 < i1: return i0
    return i1

cdef inline _ensure_code(arr):
    if hasattr(arr, "units"):
        # If we use str, we go through a pretty gnarly stack of sympy
        # functions.  We can save a surprising amount by looking at the name
        # instead.
        if getattr(arr.units.expr, "name", None) == "code_length":
            return arr
        if "code_length" == str(arr.units):
            return arr
        arr.convert_to_units("code_length")
    return arr

ctypedef fused any_float:
    np.float32_t
    np.float64_t
