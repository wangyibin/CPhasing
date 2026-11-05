import cooler
import h5py
import numpy as np
import pandas as pd
import polars as pl
import pytest

from cphasing import plot


@pytest.mark.parametrize('nbins,expected', [
    (0, pl.Int32), (1, pl.Int32), (2**31, pl.Int32),
    (2**31 + 1, pl.Int64), (2**32 + 1, pl.Int64), (2**63, pl.Int64),
])
def test_bin_id_width_uses_the_largest_zero_based_id(nbins, expected):
    assert plot._bin_id_dtype(nbins) == expected


@pytest.mark.parametrize('nbins', [-1, 2**63 + 1])
def test_bin_id_width_rejects_unrepresentable_domains(nbins):
    with pytest.raises(ValueError, match='signed 64-bit bin IDs'):
        plot._bin_id_dtype(nbins)


@pytest.fixture
def contig_input(tmp_path):
    matrix = tmp_path / 'contigs.cool'
    bins = pd.DataFrame({'chrom': ['utgA', 'utgA', 'utgB'],
                         'start': [0, 10, 0], 'end': [10, 20, 10]})
    pixels = pd.DataFrame({'bin1_id': [0, 0], 'bin2_id': [1, 2], 'count': [7, 11]})
    cooler.create_cooler(str(matrix), bins, pixels)
    agp = tmp_path / 'assembly.agp'
    agp.write_text(
        'chrA\t1\t10\t1\tU\t10\tscaffold\tyes\tna\n'
        'chrA\t11\t30\t2\tW\tutgA\t1\t20\t+\n'
        'chrB\t1\t10\t1\tU\t10\tscaffold\tyes\tna\n'
        'chrB\t11\t20\t2\tW\tutgB\t1\t10\t+\n')
    return matrix, agp


@pytest.mark.parametrize('wide_old,wide_new', [(False, False), (True, False), (False, True), (True, True)])
def test_selected_width_reaches_mapping_and_cooler(
        tmp_path, monkeypatch, contig_input, wide_old, wide_new):
    matrix, agp = contig_input
    choose = plot._bin_id_dtype

    def selected_width(nbins):
        # Exercise both production branches using small real Cooler files;
        # sparse large-ID mapping is tested separately below.
        if (nbins == 3 and wide_old) or (nbins == 5 and wide_new):
            return pl.Int64
        return choose(nbins)

    monkeypatch.setattr(plot, '_bin_id_dtype', selected_width)
    mapping, bins = plot.build_bin_mapping(cooler.Cooler(str(matrix)), plot.import_agp(agp)[0], 10)
    assert mapping.schema['old'] == (pl.Int64 if wide_old else pl.Int32)
    assert mapping.schema['new'] == (pl.Int64 if wide_new else pl.Int32)
    assert mapping.select('old', 'new').rows() == [(0, 1), (1, 2), (2, 4)]
    assert len(bins) == 5

    output = plot.adjust_matrix(str(matrix), str(agp), outprefix=str(tmp_path / 'out'), threads=1)
    result = cooler.Cooler(output).pixels()[:]
    assert list(result.itertuples(index=False, name=None)) == [(1, 2, 7), (1, 4, 11)]
    with h5py.File(output, 'r') as handle:
        for name in ['bin1_id', 'bin2_id']:
            dataset = handle['pixels'][name]
            assert dataset.dtype == np.dtype('int64' if wide_new else 'int32')
            assert dataset.compression == 'gzip' and dataset.compression_opts == 6


@pytest.mark.parametrize('source_base,target_base', [
    (2**31, 0),
    (0, 2**31 - 2),
    (0, 2**31),
    (2**32, 2**32),
    (2**53 + 1, 2**53 + 1),
    (2**63 - 3, 2**63 - 2),
])
def test_large_ids_survive_joins_parquet_and_global_aggregation(tmp_path, source_base, target_base):
    old_dtype = plot._bin_id_dtype(source_base + 3)
    new_dtype = plot._bin_id_dtype(target_base + 2)
    mapping = pl.DataFrame({
        'old': [source_base, source_base + 1],
        'new': [target_base, target_base + 1],
        'source_contig': ['utgA', 'utgB'], 'copy_index': [0, 0],
    }, schema={'old': old_dtype, 'new': new_dtype,
               'source_contig': pl.String, 'copy_index': pl.Int32})
    pixels = pd.DataFrame({
        'bin1_id': np.array([source_base, source_base + 1, source_base + 1, source_base, -1], dtype=np.int64),
        'bin2_id': np.array([source_base + 1, source_base, source_base + 1, source_base + 2, source_base + 1], dtype=np.int64),
        'count': [7, 11, 3, 13, 17],
    })
    for index, chunk in enumerate([pixels.iloc[:2], pixels.iloc[2:]]):
        assert plot.process_chunk(chunk, mapping, tmp_path, index, new_dtype, pl.Int32)
        frame = pl.read_parquet(tmp_path / f'chunk_{index}.parquet')
        assert frame['bin1_id'].dtype == frame['bin2_id'].dtype == new_dtype

    result = plot._aggregate_matrix_chunks(tmp_path, target_base + 2)
    assert result.rows() == [(target_base, target_base + 1, 18), (target_base + 1, target_base + 1, 3)]
    assert result['bin1_id'].dtype == result['bin2_id'].dtype == new_dtype


def test_copy_distribution_preserves_large_bin_and_copy_ids(tmp_path):
    source, target, copy = 2**32, 2**32 + 10, 2**31
    mapping = pl.DataFrame({
        'old': [source, source, source + 1, source + 1],
        'new': [target, target + 2, target + 1, target + 3],
        'source_contig': ['utgA', 'utgA', 'utgB', 'utgB'],
        'copy_index': [copy, copy + 1, copy, copy + 1],
    }, schema={'old': pl.Int64, 'new': pl.Int64, 'source_contig': pl.String, 'copy_index': pl.Int64})
    pixels = pd.DataFrame({'bin1_id': [source, source], 'bin2_id': [source, source + 1], 'count': [7, 11]})

    assert plot.process_chunk(pixels, mapping, tmp_path, 0, pl.Int64, pl.Int32, distribute_copies=True)
    result = plot._aggregate_matrix_chunks(tmp_path, target + 4)

    assert result.rows() == [(target, target, 1.75), (target, target + 1, 2.75),
                             (target, target + 2, 3.5),
                             (target, target + 3, 2.75), (target + 1, target + 2, 2.75),
                             (target + 2, target + 2, 1.75), (target + 2, target + 3, 2.75)]
    assert result['count'].sum() == 18
    assert result['count'].dtype == pl.Float64


class BinTable:
    def __init__(self, bins):
        self.table = bins

    def bins(self):
        return self.table


def test_large_coordinates_do_not_widen_small_bin_ids_or_round_offsets():
    # Float-based ceil would lose the final bin of chrA at this boundary.
    step = 2**53
    bins = pd.DataFrame({'chrom': ['utgA', 'utgA', 'utgB'],
                         'start': [0, step, 0], 'end': [step, step + 1, step]})
    agp = pd.DataFrame({'id': ['utgA', 'utgB'], 'start': [1, 1], 'end': [step + 1, step],
                        'tig_start': [1, 1], 'tig_end': [step + 1, step], 'orientation': ['+', '+']},
                       index=['chrA', 'chrB'])

    mapping, new_bins = plot.build_bin_mapping(BinTable(bins), agp, step)

    assert mapping.schema['old'] == mapping.schema['new'] == pl.Int32
    assert mapping.select('old', 'new').rows() == [(0, 0), (1, 1), (2, 2)]
    assert list(new_bins.itertuples(index=False, name=None)) == [
        ('chrA', 0, step), ('chrA', step, step + 1), ('chrB', 0, step)]


def test_last_bin_end_does_not_overflow_int64():
    step, end = 2**62, 2**63 - 1
    bins = pd.DataFrame({'chrom': ['utgA', 'utgA'], 'start': [0, step], 'end': [step, end]})
    agp = pd.DataFrame({'id': ['utgA'], 'start': [1], 'end': [end], 'tig_start': [1],
                        'tig_end': [end], 'orientation': ['+']}, index=['chrA'])

    mapping, new_bins = plot.build_bin_mapping(BinTable(bins), agp, step)

    assert mapping.select('old', 'new').rows() == [(0, 0), (1, 1)]
    assert new_bins['end'].tolist() == [step, end]
    assert new_bins['start'].dtype == new_bins['end'].dtype == np.dtype('int64')
