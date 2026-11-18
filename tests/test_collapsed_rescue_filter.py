from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from cphasing.algorithms import hypergraph as hg
from cphasing.collapse import CollapsedRescue, _rescue_clique_diagonal


def assert_diagonal_matches(H, min_weight=2.):
    before = [getattr(H, field).copy() for field in ("data", "indices", "indptr")]
    expected = hg.HyperGraph.clique_expansion_init(H, min_weight=min_weight).diagonal()
    actual = _rescue_clique_diagonal(H, min_weight=min_weight)
    np.testing.assert_array_equal(actual, expected)
    for field, values in zip(("data", "indices", "indptr"), before):
        np.testing.assert_array_equal(getattr(H, field), values)
    return actual


@pytest.mark.parametrize("use_mkl", [False, True])
@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int32])
def test_rescue_diagonal_unsorted_rows(monkeypatch, use_mkl, dtype):
    if use_mkl and not hg.HAS_MKL:
        pytest.skip("MKL is unavailable")
    monkeypatch.setattr(hg, "HAS_MKL", use_mkl)
    for seed in range(24):
        rng = np.random.default_rng(seed)
        raw = rng.integers(0, 4, size=(41, 173)).astype(dtype)
        raw[rng.random(raw.shape) < .8] = 0
        H = csr_matrix(raw)
        for row in range(H.shape[0]):
            begin, end = H.indptr[row:row+2]
            order = rng.permutation(end-begin)
            H.indices[begin:end] = H.indices[begin:end][order]
            H.data[begin:end] = H.data[begin:end][order]
        H.has_sorted_indices = False
        assert_diagonal_matches(H)


@pytest.mark.parametrize("degree", [0, 1, 2, 50, 130])
def test_rescue_diagonal_empty_rows_and_edge_degrees(degree):
    raw = np.zeros((degree+2, 5), dtype=np.float32)
    raw[:degree, 0] = 1
    if degree:
        raw[0, 2] = 3
    assert_diagonal_matches(csr_matrix(raw))


@pytest.mark.parametrize("min_weight", [0., 2., 20., 21.])
def test_rescue_diagonal_min_weight(min_weight):
    assert_diagonal_matches(csr_matrix(np.ones((2, 20), dtype=np.float32)), min_weight)


@pytest.mark.parametrize("case", ["duplicates", "float64", "csc", "nonfinite"])
def test_rescue_diagonal_falls_back(case):
    if case == "duplicates":
        H = csr_matrix((np.array([1., 2., 1., 3.], np.float32),
                        np.array([2, 2, 0, 2]), np.array([0, 3, 4])), shape=(2, 4))
    else:
        H = csr_matrix(np.ones((2, 3), dtype=np.float32))
        if case == "float64":
            H = H.astype(np.float64)
        elif case == "csc":
            H = H.tocsc()
        else:
            H.data[0] = np.nan
    kernel = hg.HyperGraph.clique_expansion_init
    expected = kernel(H, min_weight=2.).diagonal()
    with patch.object(hg.HyperGraph, "clique_expansion_init", wraps=kernel) as original:
        np.testing.assert_array_equal(_rescue_clique_diagonal(H, 2.), expected)
    original.assert_called_once()


def test_rescue_filter_preserves_float32_threshold_boundary():
    # 19 pairwise edges plus 3 degree-four edges sum mathematically to 20.
    # Original sequential float32 accumulation rounds above 20, retaining
    # the first two contigs; a float64 sum would incorrectly remove them.
    raw = np.ones((4, 22), dtype=np.float32)
    raw[2:, :19] = 0
    H = csr_matrix(raw)
    diagonal = assert_diagonal_matches(H)
    assert np.all(diagonal[:2] > 20.)
    obj = SimpleNamespace(H=H, vertices=np.array(["a", "b", "c", "d"]),
                          min_weight=2., min_cis_weight=20.)
    with patch.object(hg.HyperGraph, "clique_expansion_init",
                      side_effect=AssertionError("fast path built full adjacency")):
        CollapsedRescue.filter_hypergraph(obj)
    np.testing.assert_array_equal(obj.vertices, ["a", "b"])


@pytest.mark.parametrize("threshold", [0., 20., 10000.])
def test_rescue_filter_output_matches_original(threshold):
    rng = np.random.default_rng(85)
    raw = rng.integers(0, 4, size=(31, 130)).astype(np.float32)
    raw[rng.random(raw.shape) < .9] = 0
    H = csr_matrix(raw)
    before = H.copy()
    vertices = np.array([f"node{i}" for i in range(H.shape[0])])
    diagonal = hg.HyperGraph.clique_expansion_init(H, min_weight=2.).diagonal()
    retained = np.flatnonzero(diagonal > threshold)
    expected = H
    if len(retained) < H.shape[0]:
        expected, _, _ = hg.extract_incidence_matrix2(H, retained)
    obj = SimpleNamespace(H=H, vertices=vertices.copy(), min_weight=2.,
                          min_cis_weight=threshold)
    CollapsedRescue.filter_hypergraph(obj)
    np.testing.assert_array_equal(obj.vertices, vertices[retained])
    assert obj.H.shape == expected.shape
    for field in ("data", "indices", "indptr"):
        np.testing.assert_array_equal(getattr(obj.H, field), getattr(expected, field))
        np.testing.assert_array_equal(getattr(H, field), getattr(before, field))
