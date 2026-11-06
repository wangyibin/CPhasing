"""Exact raw-coordinate counts for pools with one contact per molecule."""
import numpy as np
from . import layout as base


class RangeIndex:
    def __init__(self, data, lengths, mask):
        self.lengths = lengths
        self.n = len(lengths)
        selected = np.flatnonzero(mask & (data['u'] != data['v']))
        u, v = data['u'][selected], data['v'][selected]
        codes = np.minimum(u, v) * self.n + np.maximum(u, v)
        sort = np.argsort(codes, kind='stable')
        self.order = selected[sort]
        self.codes, self.starts, self.counts = np.unique(codes[sort], return_index=True, return_counts=True)
        self.a, self.b = self.codes // self.n, self.codes % self.n
        self.degree = np.bincount(np.r_[self.a, self.b], weights=np.r_[self.counts, self.counts],
                                  minlength=self.n).astype(np.int64)
        self.incident = [np.flatnonzero((self.a == node) | (self.b == node)) for node in range(self.n)]
        self.xs, self.ys, self.y_by_x = [], [], []
        for start, count in zip(self.starts, self.counts):
            records = self.order[start:start+count]
            swap = data['u'][records] > data['v'][records]
            x = np.where(swap, data['y'][records], data['x'][records])
            y = np.where(swap, data['x'][records], data['y'][records])
            order = np.argsort(x, kind='stable')
            self.xs.append(x[order])
            self.y_by_x.append(y[order])
            self.ys.append(np.sort(y))

    def bounds(self, layout, lo, hi, closed=(True, True)):
        starts, _ = base.layout(*layout, self.lengths)
        signs = layout[1]
        low = np.where(signs > 0, lo-starts, self.lengths-(hi-starts))
        high = np.where(signs > 0, hi-starts, self.lengths-(lo-starts))
        lc = np.where(signs > 0, closed[0], closed[1])
        hc = np.where(signs > 0, closed[1], closed[0])
        full = ((low < 0) | ((low == 0) & lc)) & ((high > self.lengths) | ((high == self.lengths) & hc))
        active = (low <= self.lengths) & (high >= 0) & (low <= high)
        return low, high, lc, hc, full, active

    @staticmethod
    def slice(values, region, node):
        low, high, lc, hc = region[:4]
        a = np.searchsorted(values, low[node], side='left' if lc[node] else 'right')
        b = np.searchsorted(values, high[node], side='right' if hc[node] else 'left')
        return int(a), max(int(a), int(b))

    def endpoints(self, region):
        full, active = region[4:]
        count = int(self.degree[full].sum())
        for node in np.flatnonzero(active & ~full):
            for pair in self.incident[node]:
                values = self.xs[pair] if self.a[pair] == node else self.ys[pair]
                a, b = self.slice(values, region, node)
                count += b-a
        return count

    def rectangle(self, first, second):
        keep = first[5][self.a] & second[5][self.b]
        full = first[4][self.a] & second[4][self.b]
        count = int(self.counts[keep & full].sum())
        for pair in np.flatnonzero(keep & ~full):
            a, b = self.a[pair], self.b[pair]
            x0, x1 = self.slice(self.xs[pair], first, a)
            y0, y1 = self.slice(self.ys[pair], second, b)
            if x0 == x1 or y0 == y1:
                continue
            if x1-x0 == self.counts[pair]:
                count += y1-y0
            elif y1-y0 == self.counts[pair]:
                count += x1-x0
            else:
                y = self.y_by_x[pair][x0:x1]
                low, high, lc, hc = second[:4]
                left = y >= low[b] if lc[b] else y > low[b]
                right = y <= high[b] if hc[b] else y < high[b]
                count += int(np.count_nonzero(left & right))
        return count

    def support(self, region):
        return self.endpoints(region) - self.rectangle(region, region)

    def bridge(self, left, right):
        # Left and right are disjoint physical intervals.
        return self.rectangle(left, right) + self.rectangle(right, left)

    def endpoint(self, node, side, width):
        low, high = (0., width) if side == 0 else (self.lengths[node]-width, self.lengths[node])
        count = 0
        for pair in self.incident[node]:
            values = self.xs[pair] if self.a[pair] == node else self.ys[pair]
            count += int(np.searchsorted(values, high, side='right') - np.searchsorted(values, low, side='left'))
        return count

    def changed_records(self, before, after):
        old, _ = base.layout(*before, self.lengths)
        new, _ = base.layout(*after, self.lengths)
        flip = before[1] != after[1]
        shift = np.where(flip, old+new+self.lengths, new-old)
        changed = (flip[self.a] != flip[self.b]) | (shift[self.a] != shift[self.b])
        parts = [self.order[start:start+count] for start, count in zip(self.starts[changed], self.counts[changed])]
        return np.concatenate(parts) if parts else np.empty(0, dtype=np.int64)

    @property
    def nbytes(self):
        arrays = [self.order, self.codes, self.starts, self.counts, self.degree,
                  *self.xs, *self.ys, *self.y_by_x]
        return sum(x.nbytes for x in arrays)
