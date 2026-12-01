from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

import pandas as pd

from cphasing.algorithms import scaffolding


class TestHaplotypeAlign(TestCase):
    def test_single_tour_per_chromosome_skips_parallel_alignment(self):
        data = pd.DataFrame(
            [["contig1", "contig2", 10, -1, 1.0]],
            columns=[1, 2, "mzShared", "strand", "similarity"],
        )
        tours = ["Chr01g1.tour", "Chr02g1.tour"]
        with patch.object(scaffolding, "Tour", side_effect=str):
            aligner = scaffolding.HaplotypeAlign(SimpleNamespace(data=data), tours, threads=14)
        with patch.object(scaffolding, "Parallel", wraps=scaffolding.Parallel) as parallel:
            aligner.run()
        parallel.assert_not_called()
