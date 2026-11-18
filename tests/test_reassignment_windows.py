import numpy as np
import polars as pl
import pytest

from cphasing import collapse as c
from test_joint_rescue_contacts import make_pqs
from test_rescue_reassignment import coherent_windows, synthetic_evidence


@pytest.mark.parametrize("seed", range(8))
def test_multishard_windows_match_molecule_sets(tmp_path, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for read in range(45):
        for fragment in range(int(rng.integers(1, 8))):
            start = int(rng.choice([-100, 0, 9955, 19955, 3000100]))
            read_start = fragment * (30 if read % 11 == 0 else 100)
            rows.append(dict(read_idx=read, chrom=str(rng.choice(["a", "b", "c"])),
                             start=start, end=start+90, read_start=read_start,
                             read_end=read_start+90,
                             mapping_quality=int(rng.choice([0, 60, 60, 60, 255])),
                             filter_reason="fail" if read % 13 == 0 else "pass"))
        if read % 4 == 0:
            rows.append(dict(rows[-1]))
    rng.shuffle(rows)
    frames = [pl.DataFrame([r for r in rows if r["read_idx"] % 3 == i]) for i in range(3)]
    # A shard without any candidates must produce no contacts.
    frames.append(pl.DataFrame([dict(rows[0], read_idx=100, chrom="c")]))
    source = tmp_path / "random.pqs"
    sizes = make_pqs(source, frames=frames)
    anchors = {"a": "second", "b": "first", "c": "first"}
    families = ["second", "first"]
    expected = {n: np.zeros((300, 2)) for n in ("a", "b")}
    for frame in frames:
        cleaned, _ = c.clean(frame)
        molecules = {}
        for row in cleaned.iter_rows(named=True):
            molecules.setdefault(row["read_idx"], []).append(row)
        for molecule in molecules.values():
            sources = {r["chrom"] for r in molecule}
            windows = {(r["chrom"], (r["start"] + r["end"]) // 2 // 10000)
                       for r in molecule if r["chrom"] in expected
                       and 0 <= (r["start"] + r["end"]) // 2 < sizes[r["chrom"]]}
            for node, window in windows:
                for anchor in sources - {node}:
                    expected[node][window, families.index(anchors[anchor])] += 1
    for threads in (1, 4, 32):
        actual = c.reassignment_windows(source, sizes, ["a", "b", "a"], anchors,
                                        families, threads=threads)
        assert actual.keys() == expected.keys()
        for node in expected:
            np.testing.assert_array_equal(actual[node], expected[node])


def test_empty_inputs_and_invalid_parameters(tmp_path):
    assert c.reassignment_windows(tmp_path, {}, [], {}, []) == {}
    result = c.reassignment_windows(tmp_path, {"a": 10500}, ["a"], {}, ["f"])
    np.testing.assert_array_equal(result["a"], np.zeros((2, 1)))
    for kwargs, message in (({"window_bp": 0}, "window size"), ({"threads": 0}, "thread count")):
        with pytest.raises(ValueError, match=message):
            c.reassignment_windows(tmp_path, {}, [], {}, [], **kwargs)


def test_reassignment_preserves_custom_loader_signature(tmp_path):
    groups, evidence = synthetic_evidence()
    result = c.reassign_placements(groups, evidence, {}, tmp_path / "source.pqs",
                                  tmp_path / "audit", window_loader=coherent_windows, threads=8)
    assert result.fixed_assignments == {"misplaced": ["southg2"]}


def test_shard_concurrency_is_capped(tmp_path, monkeypatch):
    source = tmp_path / "source.pqs"
    sizes = make_pqs(source)
    shard = source / "q1/0.parquet"
    monkeypatch.setattr(c, "validate_source", lambda *args: [shard] * 9)
    executors = []
    executor = c.ThreadPoolExecutor

    def capture_executor(*, max_workers):
        executors.append(max_workers)
        return executor(max_workers=max_workers)

    monkeypatch.setattr(c, "ThreadPoolExecutor", capture_executor)
    counts = c.reassignment_windows(source, sizes, ["a"], {"b": "f"}, ["f"], threads=32)
    assert executors == [8]
    assert counts["a"].sum() == 18
