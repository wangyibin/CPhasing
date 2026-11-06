"""Optional fused scorer; model buffers live for one chromosome/worker."""
import os
from pathlib import Path
import sys
import numpy as np

from .kernels import BACKEND

try:
    fallback_root = os.environ.get('CPHASING_INVERSION_FALLBACK')
    if fallback_root and Path(fallback_root).resolve() == Path(__file__).resolve().parents[3]:
        raise ImportError('activation could not verify/build the extension for this checkout')
    from . import _native
    _native_error = None
except (ImportError, OSError) as error:
    _native = None
    _native_error = str(error)


def unavailable_reason():
    return _native_error or 'optional inversion extension is unavailable'


def inversion_backend():
    # The native kernel is validated against the ordered NumPy fallback. Keep
    # the existing Numba path intact when Numba is installed.
    return 'native' if _native is not None and BACKEND == 'numpy' else BACKEND


def scan_available():
    """Older optional builds remain usable for scoring, without scan bounds."""
    return inversion_backend() == 'native' and all(hasattr(_native, name) for name in (
        'prepare_bounds', 'reversal_bounds', 'ordered_sums', 'graph_reversals'))


def input_available():
    """PQS kernels are independent of the NumPy/Numba scoring backend."""
    return sys.byteorder == 'little' and _native is not None and all(hasattr(_native, name) for name in (
        'input_hash_strings', 'input_map_points', 'input_partition_ids', 'input_radix_count'))


class NativeKernel:
    def __init__(self, model):
        arrays = [np.require(x, dtype=dtype, requirements=['C', 'A']) for x, dtype in (
            (model.ca, np.int32), (model.cb, np.int32),
            (model.owners[model.ca], np.int32), (model.owners[model.cb], np.int32),
            (model.counts, np.float64), (model.exposure, np.float64),
            (model.f, np.float64), (model.logf, np.float64))]
        self.context = _native.prepare(*arrays, float(model.step), model.n, len(model.owners))
        self.inside = np.zeros(model.n, dtype=np.uint8)

    def score(self, old, newp, order, a, b):
        self.inside.fill(0)
        self.inside[order[a:b+1]] = 1
        return _native.score(self.context, self.inside, old, newp)
