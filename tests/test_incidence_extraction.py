"""Compare extraction storage and edge indices against the original CSC path."""
from unittest.mock import patch

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from cphasing.algorithms.hypergraph import extract_incidence_matrix2


def reference_extract(mat, idx):
    A = mat[idx]
    if A.nnz > 0:
        sums = np.bincount(A.indices, weights=A.data, minlength=A.shape[1])
        mask = sums > 1
        retained = np.where(mask)[0]
        removed = np.where(~mask)[0]
        if len(retained) < A.shape[1]:
            A = A.tocsc()[:, retained].tocsr()
    else:
        removed = np.array([])
        retained = np.array([])
    return A, removed, retained


def assert_extraction_matches(H, idx):
    before = [getattr(H, field).copy() for field in ("data", "indices", "indptr")]
    expected, removed, retained = reference_extract(H, idx)
    actual, actual_removed, actual_retained = extract_incidence_matrix2(H, idx)
    assert actual.shape == expected.shape
    assert type(actual) is type(expected)
    assert actual.dtype == expected.dtype
    for a, b in ((actual_removed, removed), (actual_retained, retained)):
        np.testing.assert_array_equal(a, b)
        assert a.dtype == b.dtype
    for field, saved in zip(("data", "indices", "indptr"), before):
        np.testing.assert_array_equal(getattr(actual, field), getattr(expected, field))
        assert getattr(actual, field).dtype == getattr(expected, field).dtype
        np.testing.assert_array_equal(getattr(H, field), saved)


@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int32])
def test_extract_unsorted_weighted_inputs(dtype):
    for seed in range(20):
        rng = np.random.default_rng(seed)
        raw = rng.integers(-1, 4, size=(17, 51)).astype(dtype)
        raw[rng.random(raw.shape) < .85] = 0
        H = csr_matrix(raw)
        for row in range(H.shape[0]):
            begin, end = H.indptr[row:row+2]
            order = rng.permutation(end-begin)
            H.indices[begin:end] = H.indices[begin:end][order]
            H.data[begin:end] = H.data[begin:end][order]
        H.has_sorted_indices = False
        for idx in (slice(None), [9, 2, 9, 0], [], np.arange(17) % 2 == 0, 3):
            assert_extraction_matches(H, idx)


@pytest.mark.parametrize("raw", [
    np.empty((0, 4)), np.empty((4, 0)), np.zeros((4, 5)), np.eye(4),
    np.ones((3, 5)),
    np.array([[0, 0, 0], [2, 0, 1], [0, 0, 0], [0, 2, 0]]),
    np.array([[0, 1.0000001, 0], [0, 0, 0]]),
])
def test_extract_empty_and_boundary_cases(raw):
    assert_extraction_matches(csr_matrix(raw, dtype=np.float32), slice(None))


def test_extract_duplicates_explicit_zeros_and_nonfinite():
    H = csr_matrix((np.array([2., 4., 0., 1., 3., 1.], np.float32),
                    np.array([2, 2, 0, 4, 1, 4]), np.array([0, 4, 4, 6])), shape=(3, 6))
    assert_extraction_matches(H, slice(None))
    H.data[0] = np.nan
    H.data[-1] = np.inf
    assert_extraction_matches(H, slice(None))


def test_extract_wide_indices_and_csc_fallback():
    H = csr_matrix(np.array([[2., 0, 1], [0, 0, 1], [0, 0, 0]], np.float32))
    H.indices = H.indices.astype(np.int64)
    H.indptr = H.indptr.astype(np.int64)
    assert_extraction_matches(H, [1, 0, 2])
    assert_extraction_matches(H.tocsc(), slice(None))


def test_extract_none_has_actionable_error():
    with pytest.raises(ValueError, match="incidence matrix"):
        extract_incidence_matrix2(None, [])


def test_extract_csr_fast_path_avoids_csc_conversion():
    H = csr_matrix(np.array([[2., 0, 1], [0, 0, 1], [0, 0, 0]], np.float32))
    with patch.object(csr_matrix, "tocsc", side_effect=AssertionError("full CSC conversion")):
        actual, removed, retained = extract_incidence_matrix2(H, slice(None))
    np.testing.assert_array_equal(removed, [1])
    np.testing.assert_array_equal(retained, [0, 2])
    np.testing.assert_array_equal(actual.toarray(), [[2., 1.], [0., 1.], [0., 0.]])
