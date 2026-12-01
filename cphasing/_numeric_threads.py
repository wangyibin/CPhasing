"""Bound implicit numeric thread pools while the pipeline manages parallelism."""
from contextlib import contextmanager
import os

from threadpoolctl import threadpool_limits


@contextmanager
def single_threaded_numeric_libraries():
    # Environment settings cover libraries imported later and spawned workers.
    names = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS")
    previous = {name: os.environ.get(name) for name in names}
    try:
        for name in names:
            os.environ[name] = "1"
        # Direct Python callers may have already initialized BLAS or OpenMP.
        with threadpool_limits(limits=1):
            yield
    finally:
        for name, value in previous.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value
