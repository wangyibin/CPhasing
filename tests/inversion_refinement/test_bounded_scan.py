"""Independent exact-score, ranking, and complete-diagnostic regression tests."""
from types import SimpleNamespace
import numpy as np
import pytest

from cphasing.algorithms.inversion import layout as base, joint_search, native
from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.histogram_model import HistogramModel
from cphasing.algorithms.inversion.scan_bounds import ScanBounds, ranked_candidates
from cphasing.algorithms.inversion import fast_proposals
from . import histogram_fixtures as fixtures, scan_reference as reference

scan_only=pytest.mark.skipif(not native.scan_available(), reason='Optional scan extension is not built')


def without_elapsed(value):
    if isinstance(value,dict):
        return {k:without_elapsed(v) for k,v in value.items() if k!='elapsed_seconds'}
    if isinstance(value,list):
        return [without_elapsed(v) for v in value]
    return value


def fixture(seed,case):
    data,lengths=fixtures.simulate(seed=seed,n=12,depth=55,
        unequal=case=='unequal',dropout=(3,7) if case=='missing' else (),hotspot=case=='hotspot')
    if case=='weighted': data['weight']=np.random.default_rng(seed+100).uniform(.01,1.,len(data['u']))
    if case=='repeated': data['read_id']//=3
    return data,lengths


@pytest.mark.parametrize('seed',[3,19,71])
@pytest.mark.parametrize('case',['ordinary','unequal','missing','weighted','repeated','hotspot'])
@scan_only
def test_every_bound_and_lazy_rank_match_original(seed,case):
    data,lengths=fixture(seed,case)
    model=HistogramModel(data,lengths,settings_for(1)['model'])
    rng=np.random.default_rng(seed)
    initial=np.arange(len(lengths),dtype=np.int32),np.ones(len(lengths),dtype=np.int8)
    state=rng.permutation(len(lengths)).astype(np.int32),rng.choice([-1,1],len(lengths)).astype(np.int8)
    joins=reference.initial_join_table(initial)
    bound=ScanBounds(model,state,joins,3.75)
    assert bound.valid
    rows=[]; expected=[]
    for a,b in zip(bound.aa,bound.bb):
        candidate=reference.align(base.reverse(*state,int(a),int(b)),initial,lengths)
        assert bound.joins[a,b]==reference.new_join_count(candidate,joins)
        actual=model.score_reversal(state,candidate,int(a),int(b))
        for block in (1,2,4,8,16):
            upper=bound.bounds(np.array([a],np.int32),np.array([b],np.int32),block)[0]
            assert actual<=upper, (seed,case,a,b,block,actual,upper)
        ticket=bound.ticket(candidate,int(a),int(b))
        rows.append((candidate,[int(a),int(b)],ticket))
        expected.append((candidate,[int(a),int(b)],actual-ticket.cost))
    expected.sort(key=lambda x:x[2],reverse=True)
    actual=list(ranked_candidates(rows))
    assert [x[1:] for x in actual]==[x[1:] for x in expected]
    threshold=expected[len(expected)//2][2]
    assert [x[1:] for x in ranked_candidates(rows,threshold)]==[x[1:] for x in expected if x[2]>threshold]


@scan_only
def test_fine_bound_and_legacy_refinement_match_batched_bounds(monkeypatch):
    data, lengths = fixture(51, 'unequal')
    model = HistogramModel(data, lengths, settings_for(1)['model'])
    state = np.arange(model.n, dtype=np.int32), np.ones(model.n, dtype=np.int8)
    joins = reference.initial_join_table(state)
    bounds = ScanBounds(model, state, joins, 3.75)
    assert bounds.valid
    batched = bounds.bounds(bounds.aa, bounds.bb, 2)
    if bounds.single_bound is not None:
        scalar = [bounds.single_bound(bounds.context, a, b) for a, b in zip(bounds.aa, bounds.bb)]
        assert np.asarray(scalar).tobytes() == batched.tobytes()
        for a, b in ((-1, 1), (1, 0), (0, model.n)):
            with pytest.raises(ValueError, match='out of bounds'):
                bounds.single_bound(bounds.context, a, b)

    monkeypatch.delattr(native._native, 'fine_bound', raising=False)
    legacy = ScanBounds(model, state, joins, 3.75)
    assert legacy.single_bound is None
    for a, b, fine in zip(bounds.aa, bounds.bb, batched):
        ticket = legacy.ticket(None, int(a), int(b))
        expected = min(ticket.upper, fine - ticket.cost)
        ticket.refine()
        assert np.float64(ticket.upper).tobytes() == np.float64(expected).tobytes()


@pytest.mark.parametrize('seed',[5,22])
@pytest.mark.parametrize('case',['ordinary','unequal','missing','weighted','repeated','hotspot'])
def test_complete_search_diagnostics_and_final_layout(seed,case):
    data,lengths=fixture(seed,case)
    initial=base.reverse(np.arange(len(lengths),dtype=np.int32),np.ones(len(lengths),dtype=np.int8),3,7)
    config=settings_for(1)
    outputs=[]
    for search in (reference.search,joint_search.search):
        pools=[{k:v[data['read_id']%4==i] for k,v in data.items()} for i in range(3)]
        model=HistogramModel(pools[0],lengths,config['model'])
        views=[model.view(pool) for pool in pools]
        outputs.append(search(model,views[0],views[1],initial,config['search'],config['decision'],confirmation=views[2]))
    for a,b in zip(outputs[0][0],outputs[1][0]): np.testing.assert_array_equal(a,b)
    assert without_elapsed(outputs[0][1])==without_elapsed(outputs[1][1])


def test_unsupported_nonmonotone_curve_uses_original_score():
    data,lengths=fixture(2,'ordinary')
    model=HistogramModel(data,lengths,settings_for(1)['model'])
    initial=np.arange(len(lengths),dtype=np.int32),np.ones(len(lengths),dtype=np.int8)
    model.f[1]=model.f[0]*2
    bounds=ScanBounds(model,initial,reference.initial_join_table(initial),2.)
    assert not bounds.valid


@pytest.mark.parametrize('n',[2,3,8,17,31])
@pytest.mark.parametrize('graph_type',['zero','tied','asymmetric','symmetric'])
@pytest.mark.parametrize('complete',[False,True])
def test_proposal_order_metadata_deduplication_and_count(n,graph_type,complete):
    rng=np.random.default_rng(901+n)
    layout=rng.permutation(n).astype(np.int32),rng.choice([-1,1],n).astype(np.int8)
    graph=rng.normal(size=(2*n,2*n))
    if graph_type=='zero': graph[:]=0.
    if graph_type=='tied': graph=np.round(graph)
    if graph_type=='symmetric': graph=graph+graph.T
    def feasible(candidate):
        return int(np.count_nonzero(candidate[1]<0))%3==0
    for callback in (None,feasible):
        a,na=reference.proposals(layout,graph,48,callback,complete)
        b,nb=fast_proposals.proposals(layout,graph,48,callback,complete)
        b=list(b)
        assert na==nb
        assert len(a)==len(b)
        for (la,pa),(lb,pb) in zip(a,b):
            assert pa==pb
            for x,y in zip(la,lb): np.testing.assert_array_equal(x,y)


@pytest.mark.parametrize('n',[128,129,256,257,348,512])
@scan_only
def test_batched_graph_scores_bit_identical_at_numpy_reduction_boundaries(n):
    rng=np.random.default_rng(803+n)
    layout=rng.permutation(n).astype(np.int32),rng.choice([-1,1],n).astype(np.int8)
    graph=rng.normal(size=(2*n,2*n))*10.**rng.integers(-4,4,size=(2*n,2*n))
    assert fast_proposals.COMPATIBLE
    for a,b in zip(joint_search.reversal_graph_scores(layout,graph),fast_proposals.reversal_graph_scores(layout,graph)):
        np.testing.assert_array_equal(a,b)


@scan_only
def test_exact_ties_preserve_stable_candidate_order():
    data,lengths=fixture(9,'ordinary')
    model=HistogramModel(data,lengths,settings_for(1)['model'])
    model.f[:]=.25;model.logf[:]=np.log(.25)
    state=np.arange(model.n,dtype=np.int32),np.ones(model.n,dtype=np.int8)
    bounds=ScanBounds(model,state,reference.initial_join_table(state),0.)
    rows=[]
    for a,b in zip(bounds.aa,bounds.bb):
        candidate=base.reverse(*state,int(a),int(b))
        rows.append((candidate,[int(a),int(b)],bounds.ticket(candidate,int(a),int(b))))
    assert [r[1] for r in ranked_candidates(rows)]==[r[1] for r in rows]


@scan_only
@pytest.mark.parametrize('case',['nonconvex','negative_bias','exposure','short_curve','fractional','nonfinite'])
def test_bound_preconditions_abstain_on_unsupported_models(case):
    data,lengths=fixture(43,'ordinary')
    model=HistogramModel(data,lengths,settings_for(1)['model'])
    state=np.arange(model.n,dtype=np.int32),np.ones(model.n,dtype=np.int8)
    if case=='nonconvex':
        model.f[1]=(model.f[0]+model.f[2])*.5001
    elif case=='negative_bias':
        model.bias[0]=-1.
    elif case=='exposure':
        model.exposure[0]+=1.
    elif case=='short_curve':
        model.f=model.f[:3];model.logf=model.logf[:3]
    elif case=='fractional':
        positions=model.positions
        model.positions=lambda layout:positions(layout)+.1
    else:
        model.logf[0]=np.inf
    bound=ScanBounds(model,state,reference.initial_join_table(state),2.)
    assert not bound.valid
    assert model.counters['bound_state_fallbacks']==1


@pytest.mark.parametrize('case',['missing','stale','numba','incompatible_sum','nonmonotone'])
def test_full_search_fallbacks_keep_complete_diagnostics(monkeypatch,case):
    if case=='missing':
        monkeypatch.setattr(native,'_native',None)
    elif case=='stale':
        if native._native is None:
            pytest.skip('Requires an installed scorer to simulate an older extension')
        monkeypatch.setattr(native,'_native',SimpleNamespace(
            prepare=native._native.prepare,score=native._native.score))
    elif case=='numba':
        monkeypatch.setattr(native,'BACKEND','numba')
    elif case=='incompatible_sum':
        monkeypatch.setattr(fast_proposals,'COMPATIBLE',False)
    data,lengths=fixture(44,'ordinary')
    initial=base.reverse(np.arange(len(lengths),dtype=np.int32),np.ones(len(lengths),dtype=np.int8),2,7)
    config=settings_for(1)
    outputs=[]
    for search in (reference.search,joint_search.search):
        model=HistogramModel(data,lengths,config['model'])
        if case=='nonmonotone':
            model.f[1]=2*model.f[0]
            model.logf[:]=np.log(model.f)
        view=model.view(data)
        outputs.append(search(model,view,view,initial,config['search'],config['decision'],confirmation=view))
        if search is joint_search.search and case in ('missing','stale','numba','nonmonotone'):
            assert model.counters['bound_states']==0
            assert model.counters['bounded_exact_evaluations']==0
    assert isinstance(outputs[1][0],tuple)
    for a,b in zip(outputs[0][0],outputs[1][0]):
        np.testing.assert_array_equal(a,b)
    assert without_elapsed(outputs[0][1])==without_elapsed(outputs[1][1])


@scan_only
def test_incompatible_sum_probe_disables_graph_kernel(monkeypatch):
    def wrong_sum(values,rows,cols,result):
        result[:]=123.
    monkeypatch.setattr(native._native,'ordered_sums',wrong_sum)
    assert not fast_proposals.sum_kernel_compatible()


@scan_only
def test_native_scan_rejects_invalid_buffers_and_indices():
    data,lengths=fixture(4,'ordinary')
    model=HistogramModel(data,lengths,settings_for(1)['model'])
    state=np.arange(model.n,dtype=np.int32),np.ones(model.n,dtype=np.int8)
    bounds=ScanBounds(model,state,reference.initial_join_table(state),2.)
    assert bounds.valid
    a=np.array([0,1],np.int32);b=np.array([1,2],np.int32);out=np.empty(2)
    for invalid in (a.astype(np.int64),a.reshape(1,2),np.arange(4,dtype=np.int32)[::2],
                    np.array([0,model.n],np.int32),np.array([-1,0],np.int32)):
        with pytest.raises((ValueError,BufferError)):
            native._native.reversal_bounds(bounds.context,invalid,b,2,out)
    with pytest.raises(ValueError,match='block size'):
        native._native.reversal_bounds(bounds.context,a,b,0,out)
    with pytest.raises(ValueError,match='buffers'):
        native._native.reversal_bounds(bounds.context,a,b,2,out[:1])
    readonly=out.copy();readonly.flags.writeable=False
    with pytest.raises((ValueError,BufferError)):
        native._native.reversal_bounds(bounds.context,a,b,2,readonly)
    buffers=[bounds.count,bounds.old,bounds.moment,bounds.bias,bounds.bias_pos,
             bounds.low,bounds.high,bounds.starts,bounds.ends,model.f,model.logf]
    for index in (0,3,5,9,10):
        wrong=buffers.copy();wrong[index]=wrong[index][:-1]
        if index==9: wrong[index]=np.empty(0)
        with pytest.raises(ValueError):
            native._native.prepare_bounds(*wrong,float(model.step),model.n,0.,1.,.01,.01)
    wrong=buffers.copy();wrong[0]=bounds.count.copy();wrong[0][0]=np.nan
    with pytest.raises(ValueError,match='finite'):
        native._native.prepare_bounds(*wrong,float(model.step),model.n,0.,1.,.01,.01)
    right=np.array([1,3],np.int32);left=np.array([0,2],np.int32);graph=np.arange(16,dtype=float)
    for rr,ll,gg,aa,bb,oo in (
        (right+4,left,graph,a,a,out), (right,left,graph,a,b,out),
        (right,left,graph[:-1],a,a,out), (right,left,graph,a,a,readonly),
        (right,left,graph,a,a,out.astype(np.float32))):
        with pytest.raises((ValueError,BufferError)):
            native._native.graph_reversals(rr,ll,gg,aa,bb,oo)
    for rows,cols in ((-1,2),(2,-1),(2,2),(2,2**30)):
        with pytest.raises(ValueError):
            native._native.ordered_sums(np.ones(2),rows,cols,out)
    with pytest.raises(ValueError,match='overlap'):
        native._native.ordered_sums(out,2,1,out)
    with pytest.raises(ValueError,match='overlap'):
        native._native.graph_reversals(right,left,graph,a,a,graph[:2])
    with pytest.raises(ValueError,match='overlap'):
        native._native.reversal_bounds(bounds.context,a,b,2,bounds.count[:2])


@scan_only
def test_nonfinite_upper_bounds_force_exact_scoring(monkeypatch):
    data,lengths=fixture(51,'ordinary')
    model=HistogramModel(data,lengths,settings_for(1)['model'])
    state=np.arange(model.n,dtype=np.int32),np.ones(model.n,dtype=np.int8)
    def overflow(context,a,b,block,out):
        out[:]=np.resize([np.nan,np.inf,-np.inf],len(out))
    monkeypatch.setattr(native._native,'reversal_bounds',overflow)
    bounds=ScanBounds(model,state,reference.initial_join_table(state),0.)
    assert bounds.valid
    rows=[];expected=[]
    for a,b in zip(bounds.aa,bounds.bb):
        candidate=base.reverse(*state,int(a),int(b))
        ticket=bounds.ticket(candidate,int(a),int(b))
        assert ticket.upper==np.inf
        rows.append((candidate,[int(a),int(b)],ticket))
        expected.append(([int(a),int(b)],model.score_reversal(state,candidate,int(a),int(b))))
    expected.sort(key=lambda x:x[1],reverse=True)
    assert [(path,score) for _,path,score in ranked_candidates(rows)]==expected
