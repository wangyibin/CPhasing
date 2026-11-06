"""Bounded, deterministic contact fixtures with known layout and optional defects."""
import numpy as np


def simulate(seed=1, n=12, depth=80., dropout=(), hotspot=False, jitter=True, unequal=False):
    rng = np.random.default_rng(seed)
    lengths = np.full(n, 1000000, dtype=np.int64)
    a, b = np.triu_indices(n*4)
    keep = ~np.isin(a//4, dropout) & ~np.isin(b//4, dropout)
    a, b = a[keep], b[keep]
    rates = depth/(1+np.abs(a-b))**1.2+.02
    if hotspot:
        rates += ((a//4 == 1) & (b//4 == n-2))*depth*.05
    counts = rng.poisson(rates)
    a, b = np.repeat(a, counts), np.repeat(b, counts)
    u, v = (a//4).astype(np.int32), (b//4).astype(np.int32)
    if unequal:
        lengths = rng.integers(650000, 1400000, n, dtype=np.int64)
    if jitter:
        x = (a % 4)*250000+rng.integers(0, 250000, len(a))+.5
        y = (b % 4)*250000+rng.integers(0, 250000, len(b))+.5
    else:
        x, y = (a % 4+.5)*250000, (b % 4+.5)*250000
    if unequal:
        x = np.floor(x*lengths[u]/1000000)+.5
        y = np.floor(y*lengths[v]/1000000)+.5
    return dict(u=u, v=v, x=x, y=y, read_id=rng.permutation(len(a)).astype(np.uint64),
                weight=np.ones(len(a))), lengths


def fingerprint(audit):
    def records(name):
        return [dict(round=r['round'], path=r['path'], order=r['candidate_order'], signs=r['candidate_signs'])
                for r in audit[name]]
    return dict(accepted=records('accepted'), rejected=records('rejected'),
                generated=audit['candidate_layouts_generated'], scored=audit['full_layouts_scored'],
                stopped=audit['stopped_at_round_limit'])


def conflicted(seed=1, n=48, depth=200., affinity_seed=19):
    """Shared pair affinity competes with within-pair spatial orientation evidence."""
    rng = np.random.default_rng(seed)
    lengths = np.full(n, 1000000, dtype=np.int64)
    a, b = np.triu_indices(n*4)
    affinity = np.random.default_rng(affinity_seed).lognormal(0., 2., (n, n))
    affinity /= np.median(affinity)
    affinity = np.minimum(affinity, 30.)
    factor = np.where(a//4 == b//4, 1., affinity[a//4, b//4])
    rates = (depth/(1+np.abs(a-b))**1.2+.02)*factor
    counts = rng.poisson(rates)
    a, b = np.repeat(a, counts), np.repeat(b, counts)
    data = dict(u=(a//4).astype(np.int32), v=(b//4).astype(np.int32),
                x=(a % 4)*250000+rng.integers(0, 250000, len(a))+.5,
                y=(b % 4)*250000+rng.integers(0, 250000, len(b))+.5,
                read_id=rng.permutation(len(a)).astype(np.uint64), weight=np.ones(len(a)))
    return data, lengths
