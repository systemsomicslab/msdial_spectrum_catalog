"""numba where it is installed; plain Python otherwise (slow, enough for the tests)."""
try:
    from numba import njit, prange
except ImportError:  # pragma: no cover
    prange = range

    def njit(*args, **kwargs):
        return args[0] if args and callable(args[0]) else (lambda f: f)
