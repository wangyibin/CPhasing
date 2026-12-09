from pathlib import Path
from unittest.mock import patch

import pytest

from cphasing.algorithms import scaffolding
from cphasing.core import AlleleTable


@pytest.fixture
def alignment_inputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    tours = []
    for chrom in range(1, 13):
        tour = Path(f"Chr{chrom:02d}g1.tour")
        tour.write_text(f"contig{chrom}+\n")
        tours.append(tour.name)

    allele_file = tmp_path / "allele.table"
    allele_file.write_text("1\t1\tcontig1\talt1\t10\t10\t10\t1.0\t-1\n")
    allele_table = AlleleTable(str(allele_file), sort=False, fmt="allele2", load_self=True)
    return allele_table, tours


def test_singleton_chromosomes_skip_parallel_alignment(alignment_inputs):
    allele_table, tours = alignment_inputs
    with patch.object(scaffolding, "Parallel", wraps=scaffolding.Parallel) as parallel:
        scaffolding.HaplotypeAlign(allele_table, tours, threads=14).run()
    parallel.assert_not_called()


def test_mixed_chromosomes_align_only_the_paired_tour(alignment_inputs):
    allele_table, tours = alignment_inputs
    alternate = Path("Chr01g2.tour")
    alternate.write_text("alt1+\n")

    scaffolding.HaplotypeAlign(allele_table, [*tours, alternate.name], threads=14).run()

    assert alternate.read_text() == "alt1-\n"
    for chrom, tour in enumerate(tours, 1):
        assert Path(tour).read_text() == f"contig{chrom}+\n"


def test_never_anchors_to_reversed_or_corrupted_first_longest_tour(tmp_path, monkeypatch):
    """Consensus alignment must flip only a reversed Chr01g1 (longest/first tour) instead of
    flipping Chr01g2..g4, and must align clean siblings even when Chr01g1 is scrambled."""
    monkeypatch.chdir(tmp_path)
    # 4 homologs x 5 contigs; Chr01g1 is longest (80 Mb) AND reversed relative to g2, g3, g4 (50 Mb)
    lengths = {}
    tours = []
    for g, clen, rev in [
        ("Chr01g1", 16_000_000, True),
        ("Chr01g2", 10_000_000, False),
        ("Chr01g3", 10_000_000, False),
        ("Chr01g4", 10_000_000, False),
    ]:
        idxs = list(reversed(range(5))) if rev else list(range(5))
        ori = "-" if rev else "+"
        for i in range(5):
            lengths[f"{g}_c{i}"] = clen
        tp = tmp_path / f"{g}.tour"
        tp.write_text(" ".join(f"{g}_c{i}{ori}" for i in idxs) + "\n")
        tours.append(tp.name)

    rows = []
    rid = 1
    gs = ["Chr01g1", "Chr01g2", "Chr01g3", "Chr01g4"]
    for a in range(4):
        for b in range(a + 1, 4):
            for i in range(5):
                # Deliberately store half in reversed (b, a) column order to test symmetric lookup
                u, v = (f"{gs[b]}_c{i}", f"{gs[a]}_c{i}") if (a + b) % 2 else (f"{gs[a]}_c{i}", f"{gs[b]}_c{i}")
                rows.append(f"{rid}\t{rid}\t{u}\t{v}\t10000\t10000\t5000\t0.9600\t1")
                rid += 1
    al_path = tmp_path / "case_a.allele.table"
    al_path.write_text("\n".join(rows) + "\n")

    flips = scaffolding.HaplotypeAlign(al_path, tours, str(tmp_path), 4, lengths).run()
    assert flips == 1
    assert (tmp_path / "Chr01g1.tour").read_text().strip() == " ".join(f"Chr01g1_c{i}+" for i in range(5))
    for g in ("Chr01g2", "Chr01g3", "Chr01g4"):
        assert (tmp_path / f"{g}.tour").read_text().strip() == " ".join(f"{g}_c{i}+" for i in range(5))


def test_local_contig_inversion_protected_by_positional_synteny(tmp_path, monkeypatch):
    """A homolog whose macro-order (p->q) is already parallel but has one large locally inverted
    contig (pulling strand vote slightly negative) must NOT be erroneously flipped."""
    monkeypatch.chdir(tmp_path)
    lengths = {}
    # g1, g2: clean 5 x 10Mb forward; g3: c0+(5M), c1-(25M inverted locally!), c2+(5M), c3+(5M), c4+(5M)
    for g in ("Chr02g1", "Chr02g2"):
        for i in range(5):
            lengths[f"{g}_c{i}"] = 10_000_000
        (tmp_path / f"{g}.tour").write_text(" ".join(f"{g}_c{i}+" for i in range(5)) + "\n")
    for i, ln in enumerate([5_000_000, 25_000_000, 5_000_000, 5_000_000, 5_000_000]):
        lengths[f"Chr02g3_c{i}"] = ln
    (tmp_path / "Chr02g3.tour").write_text("Chr02g3_c0+ Chr02g3_c1- Chr02g3_c2+ Chr02g3_c3+ Chr02g3_c4+\n")

    rows = []
    rid = 1
    gs = ["Chr02g1", "Chr02g2", "Chr02g3"]
    for a in range(3):
        for b in range(a + 1, 3):
            for i in range(5):
                # Give c1 larger mzShared (4000) vs 1000 each for c0,c2,c3,c4 so raw strand sum is 0 / slightly negative
                sh = 5000 if i == 1 else 1000
                rows.append(f"{rid}\t{rid}\t{gs[a]}_c{i}\t{gs[b]}_c{i}\t{sh * 2}\t{sh * 2}\t{sh}\t0.9700\t1")
                rid += 1
    al_path = tmp_path / "inv.allele.table"
    al_path.write_text("\n".join(rows) + "\n")

    flips = scaffolding.HaplotypeAlign(
        al_path, ["Chr02g1.tour", "Chr02g2.tour", "Chr02g3.tour"], str(tmp_path), 2, lengths
    ).run()
    assert flips == 0
    assert (tmp_path / "Chr02g3.tour").read_text().strip().startswith("Chr02g3_c0+")


def test_shared_collapsed_contigs_and_gz_and_dir_with_g(tmp_path):
    """Align homologs sharing collapsed contigs even when allele rows are empty, support .gz tables,
    and handle tour paths whose parent directory contains the letter 'g'."""
    import gzip

    sub = tmp_path / "grouping_dir"
    sub.mkdir()
    t1 = sub / "Chr03g1.tour"
    t2 = sub / "Chr03g2.tour"
    t3 = sub / "Chr03g3.tour"
    # Shared collapsed contigs col0..col3; t1 is reversed relative to t2 and t3
    t1.write_text("col3- col2- col1- col0-\n")
    t2.write_text("col0+ col1+ col2+ col3+\n")
    t3.write_text("col0+ col1+ col2+ col3+\n")

    gz_at = tmp_path / "empty.allele.table.gz"
    with gzip.open(gz_at, "wt") as fh:
        fh.write("#col0 1000000 20000 0\n#col1 1000000 20000 0\n#col2 1000000 20000 0\n#col3 1000000 20000 0\n")

    flips = scaffolding.HaplotypeAlign(gz_at, [str(t1), str(t2), str(t3)], str(sub), 2).run()
    assert flips == 1
    assert t1.read_text().strip() == "col0+ col1+ col2+ col3+"
    assert t2.read_text().strip() == "col0+ col1+ col2+ col3+"
    assert t3.read_text().strip() == "col0+ col1+ col2+ col3+"


def test_bridged_subtrees_and_large_ploidy_spectral_consensus():
    """Verify full component merging across two subtrees (fixing old run_mst else:pass bug)
    and large-ploidy K=16 spectral + MST + coordinate-ascent recovery."""
    import numpy as np

    # Two strongly coupled pairs (0-1, 2-3) bridged by a cross-edge (1-2 with negative sign)
    # Old run_mst skipped edge (1-2) because both endpoints were already visited!
    S_bridge = np.array(
        [
            [0.0, 20.0, 0.0, 0.0],
            [20.0, 0.0, -5.0, 0.0],
            [0.0, -5.0, 0.0, 20.0],
            [0.0, 0.0, 20.0, 0.0],
        ]
    )
    signs_b = scaffolding._solve_consensus_signs(
        S_bridge,
        lengths=[50e6, 50e6, 50e6, 50e6],
        plus_minus_bp=[50e6, 50e6, -50e6, -50e6],
        names=["Chr01g1", "Chr01g2", "Chr01g3", "Chr01g4"],
    )
    # Must flip pair (2, 3) together so all 4 are parallel and on '+' strand
    assert signs_b == [1, 1, -1, -1], signs_b

    # K=16 (> 14 exact threshold) with 5 minority flipped homologs (including index 0 longest)
    k = 16
    true_flip = {0, 3, 7, 11, 14}
    true_s = np.array([-1.0 if i in true_flip else 1.0 for i in range(k)], dtype=np.float64)
    S_big = np.outer(true_s, true_s) * 20.0
    np.fill_diagonal(S_big, 0.0)
    for u, v in [(0, 1), (0, 2), (3, 4), (5, 6), (8, 9), (10, 12)]:
        S_big[u, v] = S_big[v, u] = -4.0

    signs_big = scaffolding._solve_consensus_signs(
        S_big,
        lengths=[80e6 - i * 1e6 for i in range(k)],
        plus_minus_bp=[10e6] * k,
        names=[f"Chr01g{i + 1}" for i in range(k)],
        exact_max_m=14,
    )
    assert signs_big == [-1 if i in true_flip else 1 for i in range(k)]

