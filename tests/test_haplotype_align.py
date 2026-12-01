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
