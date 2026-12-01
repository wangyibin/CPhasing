"""Native PQS preparation must preserve the established parser and exact weights."""
from pathlib import Path
import numpy as np
import polars as pl
import pyarrow as pa
import pytest
from cphasing.algorithms.inversion import contacts as reference, fast_input as fast, native
from . import test_contact_preparation as fixtures

pytestmark = pytest.mark.skipif(not native.input_available(), reason='Optional PQS native kernels are unavailable')


@pytest.mark.parametrize('scope',['','0.parquet','长范围\0内嵌']+[str(i)*127 for i in range(2)])
@pytest.mark.parametrize('seed',[0,42,-81,2**80])
def test_hash_bytes_equal_hashlib_for_block_boundaries_unicode_and_slices(scope,seed):
    rng=np.random.default_rng(612)
    strings=['x'*n for n in [1,2,3,7,8,120,125,126,127,128,129,255,256,257,511,1024]]
    strings+=['读段αβ','a\0b','0','-1','None','NaN']
    strings += [bytes(rng.integers(1,128,size=int(rng.integers(1,201)),dtype=np.uint8)).decode('ascii') for _ in range(200)]
    array=pa.array(['skip',*strings,'skip'],type=pa.large_string()).slice(1,len(strings))
    actual=fast.hash_ids(array,np.ones(len(array),np.uint8),scope,seed)
    expected=np.array([reference._molecule_id(scope,value,seed) for value in strings],np.uint64)
    np.testing.assert_array_equal(actual,expected)


@pytest.mark.parametrize('invalid',['','.', '*','nan',None])
def test_invalid_ids_validate_only_passing_rows(invalid):
    array=pa.array(['valid',invalid],pa.large_string())
    with pytest.raises(ValueError,match='molecule/read IDs'):
        fast.hash_ids(array,np.ones(2,np.uint8),'',42)
    actual=fast.hash_ids(array,np.array([1,0],np.uint8),'',42)
    assert actual[0]==reference._molecule_id('','valid',42)


@pytest.mark.parametrize('quality',[0,10])
@pytest.mark.parametrize('scope',['','0.parquet'])
@pytest.mark.parametrize('categorical',[False,True])
def test_batch_mapping_stats_ids_order_match_reference(quality,scope,categorical):
    rng=np.random.default_rng(63)
    n=3000
    frame=pl.DataFrame(dict(read_idx=[f'm{i%119}' for i in range(n)],
        chrom1=rng.choice(['a','b','c','d','missing'],n),chrom2=rng.choice(['a','b','c','d','missing'],n),
        pos1=rng.integers(-2,401,n),pos2=rng.integers(-2,401,n),
        mapq=rng.choice([0,5,60],n),mapq1=[60]*n,mapq2=rng.choice([0,5,60],n)))
    if categorical:frame=frame.with_columns(pl.col('chrom1','chrom2').cast(pl.Categorical))
    batch=frame.to_arrow().to_batches()[0]
    actual,groups,ids,stats=fast.prepare_batch(batch,fast.PlacementIndex(fixtures.mapping()),scope,quality,42)
    expected,eids,estats=reference._prepare_batch(frame.rename({'read_idx':'molecule'}),
        reference._placement_frame(fixtures.mapping()),scope,quality,42)
    assert stats==estats
    np.testing.assert_array_equal(ids,eids)
    np.testing.assert_array_equal(groups,expected['group'].to_numpy())
    for key in reference.CONTACT_DTYPE.names:
        np.testing.assert_array_equal(actual[key],expected[key].to_numpy())


@pytest.mark.parametrize('numeric',[False,True])
def test_partial_bins_boundaries_and_duplicate_placements(numeric):
    points=[10,11,60,61,80,81,180,181]
    frame=pl.DataFrame(dict(read_idx=list(range(len(points))) if numeric else list(map(str,points)),
        chrom1=['a']*len(points),chrom2=['b']*len(points),pos1=points,pos2=[1]*len(points)))
    actual,groups,ids,stats=fast.prepare_batch(frame.to_arrow().to_batches()[0],fast.PlacementIndex(fixtures.mapping()),'',0,42)
    expected,eids,estats=reference._prepare_batch(frame.rename({'read_idx':'molecule'}),
        reference._placement_frame(fixtures.mapping()),'',0,42)
    assert stats==estats
    for key in reference.CONTACT_DTYPE.names:np.testing.assert_array_equal(actual[key],expected[key].to_numpy())
    np.testing.assert_array_equal(ids,eids)


@pytest.mark.parametrize('n',[0,1,99,100000])
def test_radix_partition_count_and_pool_statistics(n):
    rng=np.random.default_rng(n)
    values=rng.integers(0,2**64-1,n,dtype=np.uint64)
    if n>10:values[::3]=values[0]
    sorted_values=values.copy();summary=np.empty(7,np.uint64)
    native._native.input_radix_count(sorted_values,summary)
    expected,counts=np.unique(values,return_counts=True)
    np.testing.assert_array_equal(sorted_values,np.sort(values))
    assert summary[0]==len(expected)
    if n:assert summary[1]==min(counts) and summary[2]==max(counts)
    for k in range(4):assert summary[3+k]==sum(expected%4==k)
    out=np.empty_like(values);offsets=np.empty(65,np.int64)
    native._native.input_partition_ids(values,6,out,offsets)
    for bucket in range(64):
        np.testing.assert_array_equal(out[offsets[bucket]:offsets[bucket+1]],values[values>>58==bucket])


@pytest.mark.parametrize('scope',['global','shard'])
@pytest.mark.parametrize('kind',['unique','uniform','nonuniform','empty'])
def test_full_preparation_preserves_weights_including_trans_and_ambiguous(tmp_path,scope,kind):
    groups=[dict(names=['a','b'],lengths=[100,100],signs=[-1,1]),dict(names=['c'],lengths=[100],signs=[1])]
    source=tmp_path/'input.pqs';(source/'q1').mkdir(parents=True)
    (source/'_metadata').write_text(repr(dict(format='pairs',is_with_mapq=True,read_idx_scope=scope)))
    for name in ('0','10','2'):
        n=6
        ids=([f'{name}_{i}' for i in range(n)] if kind=='unique' else
             ['repeat']*n if kind=='uniform' else ['repeat']*5+[f'unique_{name}'])
        pl.DataFrame(dict(read_idx=ids,chrom1=['a']*n,chrom2=['b','c','missing','b','b','b'],
            pos1=[1,2,3,4,5,6],pos2=[2,3,4,500,5,6],mapq=[0]*n if kind=='empty' else [60]*n)).write_parquet(source/'q1'/f'{name}.parquet')
    outputs=[]
    for name,implementation in [('columnar',reference._prepare_contacts_columnar),('native',reference.prepare_contacts)]:
        directory=tmp_path/name;directory.mkdir()
        files,stats=implementation(source,groups,directory,threads=2)
        preparation=stats.pop('preparation')
        if name=='native':
            assert preparation['backend']=='native-pqs'
            assert preparation['uniform_index_elided']==(kind in ('unique','uniform'))
            assert (directory/'molecule_ids.npy').exists()==(kind in ('nonuniform','empty'))
        else:
            reference_files=files
        if name=='native':
            for expected,actual in zip(reference_files,files,strict=True):
                assert [Path(p).name for p in actual]==[Path(p).name for p in expected]
                for a,b in zip(expected,actual,strict=True):assert Path(a).read_bytes()==Path(b).read_bytes()
        outputs.append((stats,[reference.load_group(paths,directory) for paths in files]))
    assert outputs[0][0]==outputs[1][0]
    for a,b in zip(outputs[0][1],outputs[1][1]):
        for pool in reference.POOLS:
            for key in a[pool]:np.testing.assert_array_equal(a[pool][key],b[pool][key])


@pytest.mark.parametrize('field',['read_idx','pos1','pos2','chrom1','chrom2','mapq','mapq2'])
@pytest.mark.parametrize('quality',[0,10])
def test_null_validation_and_filter_order_match_reference(field,quality):
    data=dict(read_idx=['x','y'],chrom1=['a','a'],chrom2=['b','b'],pos1=[11,12],pos2=[1,2],mapq=[0,60],mapq2=[60,60])
    data[field][0]=None
    frame=pl.DataFrame(data);batch=frame.to_arrow().to_batches()[0]
    expected_error=None
    try:
        expected,ids,stats=reference._prepare_batch(frame.rename({'read_idx':'molecule'}),
            reference._placement_frame(fixtures.mapping()),'',quality,42)
    except ValueError as error:expected_error=error
    if expected_error is not None:
        with pytest.raises(ValueError,match=str(expected_error).replace('.','\\.')):
            fast.prepare_batch(batch,fast.PlacementIndex(fixtures.mapping()),'',quality,42)
    else:
        actual,groups,aids,astats=fast.prepare_batch(batch,fast.PlacementIndex(fixtures.mapping()),'',quality,42)
        assert astats==stats
        np.testing.assert_array_equal(aids,ids)
        for key in reference.CONTACT_DTYPE.names:np.testing.assert_array_equal(actual[key],expected[key].to_numpy())


def test_unsigned_coordinate_overflow_is_filtered_before_cast():
    frame = pl.DataFrame(dict(read_idx=['bad', 'good'], chrom1=['a', 'a'], chrom2=['b', 'b'],
                              pos1=pl.Series([2**64-1, 11], dtype=pl.UInt64), pos2=[1, 2], mapq=[0, 60]))
    actual, groups, ids, stats = fast.prepare_batch(
        frame.to_arrow().to_batches()[0], fast.PlacementIndex(fixtures.mapping()), '', 10, 42)
    expected, eids, estats = reference._prepare_batch(
        frame.rename({'read_idx': 'molecule'}), reference._placement_frame(fixtures.mapping()), '', 10, 42)
    assert stats == estats
    np.testing.assert_array_equal(ids, eids)
    for key in reference.CONTACT_DTYPE.names:
        np.testing.assert_array_equal(actual[key], expected[key].to_numpy())


def test_empty_placement_intervals_do_not_create_ambiguity():
    placements = {'a': [(0, 0, 0, '+', 0, 0, 0, 1), (0, 10, 0, '+', 0, 1, 10, 1)]}
    frame = pl.DataFrame(dict(read_idx=['m'], chrom1=['a'], chrom2=['a'], pos1=[1], pos2=[10]))
    records, groups, ids, stats = fast.prepare_batch(
        frame.to_arrow().to_batches()[0], fast.PlacementIndex(placements), '', 0, 42)
    expected, eids, estats = reference._prepare_batch(
        frame.rename({'read_idx': 'molecule'}), reference._placement_frame(placements), '', 0, 42)
    assert stats == estats
    for key in reference.CONTACT_DTYPE.names:
        np.testing.assert_array_equal(records[key], expected[key].to_numpy())


@pytest.mark.parametrize('offsets', [[-1, 1], [0, 2], [1, 0]])
def test_hash_rejects_out_of_bounds_offsets(offsets):
    with pytest.raises(ValueError, match='offsets'):
        native._native.input_hash_strings(np.array([65], np.uint8), np.array(offsets, np.int64),
            np.ones(1, np.uint8), np.array([42], np.uint8), np.empty(1, np.uint64))


@pytest.mark.parametrize('problem', ['shape', 'dtype', 'stride', 'alignment', 'length', 'readonly'])
def test_hash_rejects_invalid_buffers(problem):
    output = np.empty(2, np.uint64)
    if problem == 'shape': output = output.reshape(1, 2)
    elif problem == 'dtype': output = np.empty(2, np.int64)
    elif problem == 'stride': output = np.empty(4, np.uint64)[::2]
    elif problem == 'alignment': output = np.ndarray(2, dtype=np.uint64, buffer=bytearray(17), offset=1)
    elif problem == 'length': output = np.empty(1, np.uint64)
    elif problem == 'readonly': output.flags.writeable = False
    with pytest.raises((ValueError, BufferError)):
        native._native.input_hash_strings(np.array([65, 66], np.uint8), np.array([0, 1, 2], np.int64),
            np.ones(2, np.uint8), np.array([42], np.uint8), output)


@pytest.mark.parametrize('problem', ['range', 'code', 'segment_shape', 'segment_alignment', 'readonly'])
def test_mapping_rejects_invalid_buffers_and_indexes(problem):
    ranges, segments = fast.PlacementIndex(fixtures.mapping()).dictionary(('a',))
    codes = np.zeros(1, np.int32)
    data = segments.view(np.uint8)
    groups, nodes, points = np.empty(1, np.int32), np.empty(1, np.int32), np.empty(1)
    if problem == 'range': ranges[1] = len(segments) + 1
    elif problem == 'code': codes[0] = 1
    elif problem == 'segment_shape': data = data[:-1]
    elif problem == 'segment_alignment': data = np.ndarray(data.size, np.uint8, buffer=bytearray(data.size + 1), offset=1)
    elif problem == 'readonly': points.flags.writeable = False
    with pytest.raises((ValueError, BufferError)):
        native._native.input_map_points(codes, np.array([11], np.int64), np.ones(1, np.uint8),
                                        ranges, data, groups, nodes, points)


@pytest.mark.parametrize('bits', [0, 9, -1, 64])
def test_partition_rejects_invalid_bucket_bits(bits):
    with pytest.raises(ValueError, match='bits'):
        native._native.input_partition_ids(np.array([1], np.uint64), bits,
                                           np.empty(1, np.uint64), np.empty(65, np.int64))


def test_radix_rejects_readonly_values_and_short_summary():
    values = np.array([2, 1], np.uint64)
    with pytest.raises(ValueError):
        native._native.input_radix_count(values, np.empty(6, np.uint64))
    values.flags.writeable = False
    with pytest.raises((ValueError, BufferError)):
        native._native.input_radix_count(values, np.empty(7, np.uint64))


def test_public_refiner_completes_native_pqs_then_parallel_search(tmp_path):
    import json
    from unittest.mock import patch
    from cphasing.algorithms.inversion import runner

    source = tmp_path / 'input.pqs'
    (source / 'q0').mkdir(parents=True)
    (source / '_metadata').write_text(repr(dict(format='pairs', is_with_mapq=False)))
    pl.DataFrame(dict(read_idx=['m1', 'm2'], chrom1=['a', 'c'], chrom2=['b', 'd'],
                      pos1=[1, 1], pos2=[2, 2])).write_parquet(source / 'q0/0.parquet')
    tours = [tmp_path / 'one.tour', tmp_path / 'two.tour']
    for path, text in zip(tours, ['a+ b-\n', 'c- d+\n']):
        path.write_text(text)
    original = [path.read_bytes() for path in tours]
    with patch.object(runner, 'ProcessPoolExecutor', wraps=runner.ProcessPoolExecutor) as search_pool:
        summary = runner.ScaffoldInversionRefiner(source, tmp_path / 'audit').run(
            tours, {name: 1000 for name in 'abcd'}, threads=2)
    assert search_pool.call_args.kwargs['mp_context'].get_start_method() == 'spawn'
    assert summary['status'] == 'complete' and summary['workers'] == 2
    assert summary['contacts']['preparation']['backend'] == 'native-pqs'
    assert summary['contacts']['molecules'] == 2
    assert [path.read_bytes() for path in tours] == original
    for index, expected in enumerate(original):
        output = Path(summary['output'])
        assert (output / 'refined' / f'{index}.tour').read_bytes() == expected
        assert json.loads((output / f'{index}.audit.json').read_text())['status'] == 'skipped'
