"""Coverage-aware contact quasi-likelihood, with molecule-level diagnostics."""
import numpy as np
from .kernels import njit
from . import layout as base


@njit
def score_positions(positions, cell_a, cell_b, counts, exposure, f, logf, step):
    total = 0.0
    for k in range(len(cell_a)):
        index = min(int(abs(positions[cell_a[k]] - positions[cell_b[k]]) / step), len(f)-1)
        total += counts[k] * logf[index] - exposure[k] * f[index]
    return total


@njit
def endpoint_graph(n, owners, centers, lengths, cell_a, cell_b, counts, exposure, windows, f, logf, step, background):
    graph = np.zeros((2*n, 2*n))
    logbg = np.log(background)
    for k in range(len(cell_a)):
        i, j = cell_a[k], cell_b[k]
        a, b = owners[i], owners[j]
        for sa in range(2):
            dx = centers[i] if sa == 0 else lengths[a] - centers[i]
            if dx > windows[2*a+sa]:
                continue
            for sb in range(2):
                dy = centers[j] if sb == 0 else lengths[b] - centers[j]
                if dy > windows[2*b+sb]:
                    continue
                index = min(int((dx + dy + 100) / step), len(f)-1)
                value = counts[k] * (logf[index] - logbg) - exposure[k] * (f[index] - background)
                graph[2*a+sa, 2*b+sb] += value
                graph[2*b+sb, 2*a+sa] += value
    return graph


def cluster_stat(values, inverse, mass, expected, model_variance=0.):
    gains = np.bincount(inverse, weights=values, minlength=len(mass)) - expected * mass / max(mass.sum(), 1e-12)
    total = float(gains.sum())
    residual = gains - total * mass / max(mass.sum(), 1e-12)
    se = float(np.sqrt(max(np.dot(residual, residual) * len(mass) / max(len(mass)-1, 1),model_variance)))
    return {"gain": total, "standard_error": se, "z": total / max(se, 1e-12),
            "lower": total - 1.96*se, "upper": total + 1.96*se}


class ContactModel:
    def __init__(self, data, lengths, settings):
        self.lengths = lengths
        self.n = len(lengths)
        self.resolution = int(settings["resolution_bp"])
        self.step = int(settings["distance_table_step_bp"])
        self.offsets = np.r_[0, np.cumsum((lengths+self.resolution-1)//self.resolution)]
        self.owners = np.repeat(np.arange(self.n, dtype=np.int32), np.diff(self.offsets))
        local = np.arange(self.offsets[-1]) - self.offsets[self.owners]
        self.centers = (local*self.resolution + np.minimum((local+1)*self.resolution, lengths[self.owners])) / 2.
        self.widths = np.minimum(self.resolution, lengths[self.owners]-local*self.resolution)
        self.training_mass = float(data["weight"].sum())
        self.training_molecules = len(np.unique(data["read_id"]))
        a, b = self.bins(data)
        self.training_bin_a,self.training_bin_b=a,b
        self.training_read_ids=data["read_id"]
        self.endpoint_target_molecules=settings["endpoint_target_molecules"]
        self.maximum_window=settings["maximum_endpoint_window_bp"]
        self.mean_pair_weight=float(np.sum(data["weight"]**2)/max(data["weight"].sum(),1e-12))
        coverage = np.bincount(np.r_[a, b], weights=np.r_[data["weight"], data["weight"]], minlength=len(self.owners))
        positive = coverage > 0
        unit = float(np.median(coverage[positive] / self.widths[positive]))
        # Zero-coverage bins are missing, never negative evidence.
        self.bias = coverage / max(unit*self.resolution, 1e-12)
        self.observed = positive
        counts = np.zeros((len(self.owners), len(self.owners)), dtype=float)
        np.add.at(counts, (np.minimum(a,b), np.maximum(a,b)), data["weight"])
        ca, cb = np.triu_indices(len(self.owners), 1)
        product = self.bias[ca] * self.bias[cb]
        distance = np.abs(self.centers[ca]-self.centers[cb])
        same = (self.owners[ca] == self.owners[cb]) & (product > 0) & (distance >= self.resolution*.75)
        self.background, self.amplitude, self.alpha, fit = self.fit_decay(counts[ca,cb], product, distance, same)
        seed_positions = base.positions(np.arange(self.n,dtype=np.int32),np.ones(self.n,dtype=np.int8),lengths,self.owners,self.centers)
        far_distance = np.abs(seed_positions[ca]-seed_positions[cb])
        far = (self.owners[ca]!=self.owners[cb]) & (product>0) & (far_distance>max(1e7,lengths.sum()/4.))
        if far.sum()>20:
            observed = float(counts[ca[far],cb[far]].sum())
            decaying = float(np.sum(product[far]*self.amplitude/(1+far_distance[far]/self.resolution)**self.alpha))
            self.background = float(np.clip((observed-decaying)/product[far].sum(),self.amplitude*1e-6,self.amplitude*.1))
        grid = (np.arange(int((lengths.sum()+100*self.n)/self.step)+3) + .5)*self.step
        self.f = self.background + self.amplitude / (1+grid/self.resolution)**self.alpha
        self.logf = np.log(self.f)
        inter = (self.owners[ca] != self.owners[cb]) & (product > 0)
        self.ca, self.cb = ca[inter].astype(np.int32), cb[inter].astype(np.int32)
        self.exposure = product[inter]
        self.counts = counts[self.ca, self.cb]
        # End windows adapt to endpoint molecule coverage and remain bounded.
        self.windows = np.zeros(self.n*2)
        endpoint_nodes = np.r_[data["u"], data["v"]]
        endpoint_points = np.r_[data["x"], data["y"]]
        endpoint_reads = np.r_[data["read_id"], data["read_id"]]
        for node in range(self.n):
            keep = endpoint_nodes == node
            for side in (0,1):
                d = endpoint_points[keep] if side == 0 else lengths[node]-endpoint_points[keep]
                rid = endpoint_reads[keep]
                if len(d):
                    ix = np.argsort(d)
                    _, unique_ix = np.unique(rid[ix], return_index=True)
                    unique_d = np.sort(d[ix[unique_ix]])
                    w = unique_d[min(len(unique_d)-1, settings["endpoint_target_molecules"]-1)]
                else:
                    w = settings["maximum_endpoint_window_bp"]
                self.windows[2*node+side] = min(lengths[node], np.clip(w, settings["minimum_endpoint_window_bp"], settings["maximum_endpoint_window_bp"]))
        self.graph = endpoint_graph(self.n, self.owners, self.centers, self.lengths, self.ca, self.cb,
                                    self.counts, self.exposure, self.windows, self.f, self.logf, self.step, self.background)
        self.unobservable = []
        for node in range(self.n):
            bins = self.owners == node
            missing = self.widths[bins & ~positive].sum()
            if missing >= 1e6 and missing / lengths[node] >= .8:
                self.unobservable.append(node)
        self.diagnostics = {"bins": len(self.owners), "observable_bins": int(positive.sum()),
            "inter_atom_cells_including_zeros": len(self.ca), "training_molecules": self.training_molecules,
            "training_molecule_weight": self.training_mass, "alpha": self.alpha, "amplitude": self.amplitude,
            "background": self.background, "decay_fit": fit, "unobservable_atoms": self.unobservable,
            "endpoint_window_range_bp": [float(self.windows.min()),float(self.windows.max())]}

    def bins(self, data):
        return tuple((self.offsets[data[node]] + np.minimum(data[point]//self.resolution,
            np.diff(self.offsets)[data[node]]-1)).astype(np.int32) for node,point in (("u","x"),("v","y")))

    def fit_decay(self, counts, product, distance, same):
        rows = []
        for lo,hi in zip((.5,1.5,3,6,12,24), (1.5,3,6,12,24,48)):
            keep = same & (distance >= lo*self.resolution) & (distance < hi*self.resolution)
            if keep.sum() >= 5 and counts[keep].sum() > 0:
                rows.append((float(np.average(distance[keep], weights=product[keep])),
                             float(counts[keep].sum()/product[keep].sum()), int(keep.sum())))
        if len(rows) >= 2:
            x = np.log1p(np.array([r[0] for r in rows])/self.resolution)
            y = np.log(np.array([r[1] for r in rows]))
            alpha = float(np.clip(-np.polyfit(x,y,1,w=np.sqrt([r[2] for r in rows]))[0], .3, 2.0))
        else:
            alpha = 1.0
        selected = same & (distance < 5e6)
        amplitude = float(counts[selected].sum() / max(np.sum(product[selected]/(1+distance[selected]/self.resolution)**alpha), 1e-12))
        amplitude = max(amplitude, 1e-8)
        background = amplitude * .002
        return background, amplitude, alpha, [{"distance_bp":d,"rate":r,"cells":n} for d,r,n in rows]

    def positions(self, layout):
        return base.positions(*layout, self.lengths, self.owners, self.centers)

    def score(self, layout):
        return float(score_positions(self.positions(layout), self.ca, self.cb, self.counts,
                                    self.exposure, self.f, self.logf, self.step))

    def cell_values(self, layout):
        p = self.positions(layout)
        ix = np.minimum((np.abs(p[self.ca]-p[self.cb])/self.step).astype(int),len(self.f)-1)
        return self.f[ix], self.logf[ix]

    def view(self, data):
        a,b = self.bins(data)
        ids, inv = np.unique(data["read_id"], return_inverse=True)
        mass = np.bincount(inv, weights=data["weight"])
        return {"data": data, "a": a, "b": b, "inverse": inv, "mass": mass,
                "molecules": len(ids), "scale": float(mass.sum()/self.training_mass)}

    def compare(self, view, before, after, local=True):
        data = view["data"]
        oldp, newp = self.positions(before), self.positions(after)
        oldi = np.minimum((np.abs(oldp[view["a"]]-oldp[view["b"]])/self.step).astype(int),len(self.f)-1)
        newi = np.minimum((np.abs(newp[view["a"]]-newp[view["b"]])/self.step).astype(int),len(self.f)-1)
        values = data["weight"]*(self.logf[newi]-self.logf[oldi])
        oldf,oldlog = self.cell_values(before)
        newf,newlog = self.cell_values(after)
        expected = self.exposure*(newf-oldf)*view["scale"]
        model_variance = self.exposure*np.maximum(oldf,newf)*(newlog-oldlog)**2*view["scale"]*self.mean_pair_weight
        stats = cluster_stat(values,view["inverse"],view["mass"],float(expected.sum()),float(model_variance.sum()))
        stats["expected_difference"] = float(expected.sum())
        stats["molecules"] = view["molecules"]
        if not local:
            return stats
        oldedges, newedges = base.adjacency(*before),base.adjacency(*after)
        diagnostics = []
        for label, layout, positions, selected_edges in (("removed",before,oldp,oldedges-newedges),
                                                         ("added",after,newp,newedges-oldedges)):
            order, signs = layout
            starts,_ = base.layout(*layout,self.lengths)
            for left,right in zip(order[:-1],order[1:]):
                edge = base.edge(left,signs[left],right,signs[right])
                if edge not in selected_edges:
                    continue
                cut = starts[right]-50
                # Context can span several tiny atoms; it is not limited to their direct pair.
                # Window selection uses TRAINING cross-junction molecules only, including
                # when comparing validation/regression views. Within-atom depth is not
                # a substitute for evidence spanning a proposed junction.
                width = float(self.resolution*2)
                ta,tb=positions[self.training_bin_a],positions[self.training_bin_b]
                train_cross=(ta<cut)!=(tb<cut)
                while True:
                    tm=train_cross & (np.abs(ta-cut)<=width) & (np.abs(tb-cut)<=width)
                    if len(np.unique(self.training_read_ids[tm]))>=self.endpoint_target_molecules or width>=self.maximum_window:
                        break
                    width=min(width*2,self.maximum_window)
                point_a,point_b = positions[view["a"]],positions[view["b"]]
                mask = ((point_a<cut)!=(point_b<cut)) & (np.abs(point_a-cut)<=width) & (np.abs(point_b-cut)<=width)
                pa,pb=positions[self.ca],positions[self.cb]
                cells = ((pa<cut)!=(pb<cut)) & (np.abs(pa-cut)<=width) & (np.abs(pb-cut)<=width)
                record = cluster_stat(values*mask,view["inverse"],view["mass"],float(expected[cells].sum()),float(model_variance[cells].sum()))
                record.update(kind=label,edge=list(edge),position_mb=float(cut/1e6),window_bp=float(width),
                              supporting_molecules=int(len(np.unique(data["read_id"][mask]))),weight=float(data["weight"][mask].sum()))
                diagnostics.append(record)
        stats["junctions"] = diagnostics
        stats["uninformed_orientation_changes"] = [int(n) for n in self.unobservable if before[1][n]!=after[1][n]]
        return stats
