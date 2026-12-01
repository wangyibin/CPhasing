"""Arrow dictionary codes must keep their meaning across PQS record batches."""
import numpy as np
import pyarrow as pa
import pytest

from cphasing.algorithms.inversion import contacts, fast_input, native


def placements():
    return {
        "a": [(0, 20, 0, "+", 3, 0, 20, 1)],
        "b": [(0, 20, 0, "+", 5, 1, 20, -1), (8, 12, 0, "-", 5, 2, 20, 1)],
        "α\0β": [(0, 20, 2, "-", 7, 4, 25, 1)],
    }


@pytest.mark.parametrize("dtype", [pa.string(), pa.large_string()])
def test_equal_sliced_dictionaries_reuse_ranges(dtype):
    index = fast_input.PlacementIndex(placements())
    first = pa.array(["a", None, "α\0β", "b"], type=dtype)
    sliced = pa.array(["padding", "a", None, "α\0β", "b", "padding"], type=dtype).slice(1, 4)
    before, _ = index.dictionary(first)
    index.dictionary(pa.array(["b", "a"], type=dtype))
    after, _ = index.dictionary(sliced)
    assert after is before


@pytest.mark.skipif(not native.input_available(), reason="Optional native mapping kernel is unavailable")
@pytest.mark.parametrize("dtype", [pa.string(), pa.large_string()])
def test_code_mapping_across_dictionaries(dtype):
    placement = placements()
    index = fast_input.PlacementIndex(placement)
    shared = pa.array(["unplaced", "a", "b", None, "α\0β", "a"], type=dtype)
    codes = pa.array([0, 1, 2, 3, None, 0, 1, 2, 3], type=pa.int8())
    positions = [1, 9, 5, 4, 2, 0, 15, 22, 4]
    keep = np.array([1, 1, 1, 1, 1, 1, 1, 1, 0], np.uint8)
    for dictionary in (shared.slice(0, 4), shared.slice(1, 4), shared.slice(2, 4),
                       pa.array(["b", "a", "α\0β", None], type=dtype),
                       pa.array(["b", "a", "α\0β", "α\0β"], type=dtype),
                       shared.slice(0, 4)):
        column = pa.DictionaryArray.from_arrays(codes, dictionary)
        groups, nodes, points = fast_input.map_side(column, pa.array(positions), keep, index)
        expected = []
        for name, pos, passed in zip(column.to_pylist(), positions, keep):
            result, reason = contacts.map_endpoint(placement, name, pos)
            if not passed or result is None:
                result = (-2 if passed and reason == "ambiguous" else -1, -1, 0.)
            expected.append(result)
        assert list(zip(groups, nodes, points)) == expected


def test_unknown_names_and_empty_placement_index():
    index = fast_input.PlacementIndex({})
    for values in ([], ["missing", None, "missing"]):
        ranges, segments = index.dictionary(pa.array(values, type=pa.string()))
        np.testing.assert_array_equal(ranges, np.zeros(2 * len(values), np.int64))
        assert len(segments) == 0


def test_placement_indexes_keep_their_own_lookups():
    names = pa.array(["a", "b"])
    first = fast_input.PlacementIndex(placements())
    second = fast_input.PlacementIndex({"b": [(0, 20, 0, "+", 42, 0, 20, 1)]})
    first_ranges, _ = first.dictionary(names)
    second_ranges, second_segments = second.dictionary(names)
    assert first_ranges[1] > first_ranges[0]
    assert second_ranges[1] == second_ranges[0]
    assert second_segments[second_ranges[2]]["group"] == 42
