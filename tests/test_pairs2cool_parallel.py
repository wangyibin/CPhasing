import gzip

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from cphasing import cooler_io
from cphasing.cli import pairs2cool
from cphasing.core import Pairs2
from cphasing.utilities import adaptive_cooler_storage


def _write_pairs(path, chrom_length=100, high_mapq=60):
    text = (
        '## pairs format v1.0.0\n#shape: upper triangle\n'
        f'#chromsize: A {chrom_length}\n#chromsize: B {chrom_length}\n'
        '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 mapq\n'
        f'r1\tA\t5\tB\t25\t+\t-\t{high_mapq}\n'
        'r2\tA\t5\tB\t25\t+\t-\t1\n'
        'r3\tA\t45\tA\t45\t+\t-\t0\n'
        'r4\tB\t65\tB\t85\t+\t-\t30\n'
    )
    if path.suffix == '.gz':
        path.write_bytes(gzip.compress(text.encode(), compresslevel=6, mtime=0))
    else:
        path.write_text(text)


def _observe_writer(monkeypatch):
    calls = []
    original = cooler_io._write_pixels

    def write(handle, datasets, iterable, workers, offset_dtype):
        sizes = []
        calls.append((workers, sizes))

        def batches():
            for batch in iterable:
                sizes.append(len(batch['count']))
                yield batch

        return original(handle, datasets, batches(), workers, offset_dtype)

    monkeypatch.setattr(cooler_io, '_write_pixels', write)
    return calls


def _check_compression(path):
    with h5py.File(path, 'r') as handle:
        for group in ('chroms', 'bins', 'pixels', 'indexes'):
            for dataset in handle[group].values():
                assert dataset.compression == 'gzip'
                assert dataset.compression_opts == 6


@pytest.mark.parametrize('extension', ['pairs', 'pairs.gz'])
@pytest.mark.parametrize('threads', [1, 2])
@pytest.mark.parametrize('min_mapq', [0, 1, 60])
def test_fast_cli_plain_and_gzip(tmp_path, monkeypatch, extension, threads, min_mapq):
    monkeypatch.chdir(tmp_path)
    pairs = tmp_path / f'sample.{extension}'
    output = tmp_path / 'output.cool'
    _write_pairs(pairs, high_mapq=59 if min_mapq == 60 else 60)
    chromsizes = tmp_path / 'chromsizes'
    chromsizes.write_text('A\t100\nB\t100\n')
    calls = _observe_writer(monkeypatch)

    result = CliRunner().invoke(pairs2cool, [
        str(pairs), str(chromsizes), str(output), '--no-low-memory',
        '-bs', '20', '-q', str(min_mapq), '-t', str(threads),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    expected = {(0, 6): 2, (8, 9): 1}
    if min_mapq == 0:
        expected[(2, 2)] = 1
    elif min_mapq == 60:
        expected = {}
    matrix = cooler.Cooler(str(output))
    actual = {(int(row.bin1_id), int(row.bin2_id)): int(row.count)
              for row in matrix.pixels()[:].itertuples(index=False)}
    assert actual == expected
    assert matrix.info['sum'] == sum(expected.values())
    assert matrix.info['nnz'] == len(expected)
    assert calls == ([(threads, [len(expected)])] if threads > 1 else [])
    _check_compression(output)


@pytest.mark.parametrize('extension', ['pairs', 'pairs.gz'])
def test_low_memory_keeps_original_writer(tmp_path, monkeypatch, extension):
    monkeypatch.chdir(tmp_path)
    pairs = tmp_path / f'sample.{extension}'
    output = tmp_path / 'output.cool'
    _write_pairs(pairs)
    chromsizes = tmp_path / 'chromsizes'
    chromsizes.write_text('A\t100\nB\t100\n')
    calls = _observe_writer(monkeypatch)
    result = CliRunner().invoke(pairs2cool, [
        str(pairs), str(chromsizes), str(output), '--low-memory',
        '-bs', '20', '-q', '0', '-t', '2',
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    assert calls == []
    matrix = cooler.Cooler(str(output))
    actual = {(int(row.bin1_id), int(row.bin2_id)): int(row.count)
              for row in matrix.pixels()[:].itertuples(index=False)}
    assert actual == {(0, 6): 2, (2, 2): 1, (8, 9): 1}
    _check_compression(output)


def test_gzip_preserves_large_coordinates(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    pairs = tmp_path / 'large.pairs.gz'
    length = 2**32 + 100
    text = (
        '## pairs format v1.0.0\n#shape: upper triangle\n'
        f'#chromsize: A {length}\n'
        '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2\n'
        f'r1\tA\t5\tA\t{2**32 + 5}\t+\t-\n'
    )
    pairs.write_bytes(gzip.compress(text.encode(), compresslevel=6, mtime=0))
    output = tmp_path / 'large.cool'
    calls = _observe_writer(monkeypatch)
    Pairs2(pairs, threads=2).to_cool(output, binsize=2**32)
    assert calls == [(2, [1])]
    with h5py.File(output, 'r') as handle:
        for name in ('bins/start', 'bins/end', 'chroms/length'):
            assert handle[name].dtype == np.dtype('uint64')
        np.testing.assert_array_equal(handle['bins/end'][:], [2**32, length])
    matrix = cooler.Cooler(str(output))
    assert matrix.pixels()[:].to_dict('list') == {
        'bin1_id': [0], 'bin2_id': [1], 'count': [1],
    }
    _check_compression(output)


def test_large_pixel_table_uses_bounded_batches(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    pairs = tmp_path / 'sample.pairs'
    _write_pairs(pairs, chrom_length=15_000)
    bin1, bin2 = np.triu_indices(1500)
    rows = 1_000_003
    pixels = pd.DataFrame({
        'bin1_id': bin1[:rows], 'bin2_id': bin2[:rows],
        'count': np.ones(rows, dtype=np.int64),
    })
    pairs_reader = Pairs2(pairs, threads=2)
    bins = cooler.binnify(pairs_reader.chromsizes.set_index('chrom')['length'], 20)
    reference = tmp_path / 'reference.cool'
    with adaptive_cooler_storage(bins):
        cooler.create.create(str(reference), bins, pixels,
                             triucheck=False, dupcheck=False, boundscheck=False)
    monkeypatch.setattr(pairs_reader, 'process_chunk_to_cool', lambda *_: pixels)
    calls = _observe_writer(monkeypatch)
    output = tmp_path / 'parallel.cool'
    pairs_reader.to_cool(output, binsize=20)
    assert calls == [(2, [1_000_000, 3])]
    matrix = cooler.Cooler(str(output))
    assert matrix.info['sum'] == rows
    pd.testing.assert_frame_equal(matrix.pixels()[:], pixels, check_dtype=False)
    with h5py.File(reference, 'r') as old, h5py.File(output, 'r') as new:
        for group in ('chroms', 'bins', 'pixels', 'indexes'):
            for name in old[group]:
                expected, actual = old[group][name], new[group][name]
                assert expected.dtype == actual.dtype
                assert expected.chunks == actual.chunks
                np.testing.assert_array_equal(expected[:], actual[:])
                if group == 'pixels':
                    for start in range(0, len(expected), expected.chunks[0]):
                        assert expected.id.read_direct_chunk((start,)) == actual.id.read_direct_chunk((start,))
    _check_compression(output)
