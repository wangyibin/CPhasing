import unittest

import pandas as pd

from cphasing.hyperpartition import HyperPartition


class TestTrimmedContigSizes(unittest.TestCase):
    def check_sizes(self, labels, lengths, expected_lengths):
        index = pd.Index(labels, name='chrom')
        partition = HyperPartition.__new__(HyperPartition)
        partition.contigsizes = pd.DataFrame({'length': lengths}, index=index)

        partition.parse_trimmed_contig()

        expected = pd.DataFrame({'length': expected_lengths}, index=index)
        pd.testing.assert_frame_equal(partition.contigsizes, expected, check_exact=True)
        self.assertEqual(list(partition.contig_sizes.items()),
                         list(expected['length'].items()))

    def test_interleaved_contigs_with_trimmed_untrimmed_and_empty_bins(self):
        self.check_sizes(
            ['ref|a|5_10', 'b|0_4', 's|7_12', 'ref|a|10_20', 'b|4_8',
             'ref|a|20_20', 'tiny|0_8'],
            [5, 4, 5, 10, 4, 0, 8],
            [10, 4, 19, 10, 4, 5, 8],
        )

    def test_shuffled_regions_keep_input_order_and_old_tie_breaking(self):
        starts = [7, 3, 5, 3, 7, 5] * 4
        lengths = [50 + i - start for i, start in enumerate(starts)]
        expected = lengths.copy()
        ordered = pd.Series(starts).sort_values().index
        expected[ordered[0]] += 3
        expected[ordered[-1]] += 3
        self.check_sizes([f'c|{start}_{50 + i}' for i, start in enumerate(starts)],
                         lengths, expected)
