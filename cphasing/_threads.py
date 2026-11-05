"""Configure native thread budgets before initializing worker thread pools."""
import os
import inspect
from contextlib import contextmanager
from functools import wraps

from joblib import parallel_config
from joblib._parallel_backends import LokyBackend


def configure_polars_threads(threads):
    """Set a startup cap without increasing an existing, stricter limit.

    Polars has one process-wide pool. This must run before its first operation;
    changing the environment cannot resize a pool that is already initialized.
    """
    limit = int(threads)
    if limit < 1:
        raise ValueError("Thread count must be at least 1; use a positive -t/--threads value.")
    try:
        limit = min(limit, max(1, int(os.environ["POLARS_MAX_THREADS"])))
    except (KeyError, ValueError):
        pass
    os.environ["POLARS_MAX_THREADS"] = str(limit)
    return limit


class PolarsLimitedLokyBackend(LokyBackend):
    """Start each shard worker with a single thread in native libraries."""

    def __init__(self, **kwargs):
        kwargs.setdefault("inner_max_num_threads", 1)
        super().__init__(**kwargs)

    def _prepare_worker_env(self, n_jobs):
        env = super()._prepare_worker_env(n_jobs)
        env["POLARS_MAX_THREADS"] = "1"
        return env


@contextmanager
def polars_thread_budget(threads):
    """Limit the parent pool and default joblib workers for one command."""
    configure_polars_threads(threads)
    with parallel_config(backend=PolarsLimitedLokyBackend()):
        yield


def with_polars_threads(function):
    """Apply the same thread budget to direct pipeline API calls."""
    signature = inspect.signature(function)

    @wraps(function)
    def run(*args, **kwargs):
        arguments = signature.bind(*args, **kwargs)
        threads = arguments.arguments.get("threads", signature.parameters["threads"].default)
        with polars_thread_budget(threads):
            return function(*args, **kwargs)

    return run
