"""numba where it is installed; plain Python otherwise (slow, enough for the tests)."""
try:
    from numba import njit, prange, get_num_threads, set_num_threads
except ImportError:  # pragma: no cover
    prange = range

    def njit(*args, **kwargs):
        return args[0] if args and callable(args[0]) else (lambda f: f)

    def get_num_threads():
        return 1

    def set_num_threads(n):
        return None
