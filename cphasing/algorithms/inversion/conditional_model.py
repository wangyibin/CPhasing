"""Profile out atom-pair affinity; infer layout from within-pair contact shape.

The per-pair normalizer includes observable zero-count cells. Entirely unlinked
pairs supply no direction evidence in this conditional model.
"""
import numpy as np
from .kernels import njit
from .contact_model import ContactModel, cluster_stat
from . import layout as base


@njit
def conditional_score(positions,ca,cb,counts,exposure,pair_ids,pair_counts,f,logf,step):
    z=np.zeros(len(pair_counts));total=0.
    for k in range(len(ca)):
        ix=min(int(abs(positions[ca[k]]-positions[cb[k]])/step),len(f)-1)
        z[pair_ids[k]]+=exposure[k]*f[ix]
        total+=counts[k]*logf[ix]
    for p in range(len(z)):
        if pair_counts[p]>0:total-=pair_counts[p]*np.log(max(z[p],1e-300))
    return total


@njit
def conditional_graph(n,owners,centers,lengths,ca,cb,counts,exposure,f,logf,step):
    observed=np.zeros((2*n,2*n));expected=np.zeros((2*n,2*n));mass=np.zeros((2*n,2*n));flat=np.zeros((2*n,2*n))
    for k in range(len(ca)):
        a,b=owners[ca[k]],owners[cb[k]]
        for sa in range(2):
            dx=centers[ca[k]] if sa==0 else lengths[a]-centers[ca[k]]
            for sb in range(2):
                dy=centers[cb[k]] if sb==0 else lengths[b]-centers[cb[k]]
                ix=min(int((dx+dy+100)/step),len(f)-1)
                e1,e2=2*a+sa,2*b+sb
                observed[e1,e2]+=counts[k]*logf[ix]
                expected[e1,e2]+=exposure[k]*f[ix]
                mass[e1,e2]+=counts[k]
                flat[e1,e2]+=exposure[k]
    graph=np.zeros((2*n,2*n))
    for i in range(2*n):
        for j in range(i+1,2*n):
            if mass[i,j]>0:
                value=observed[i,j]-mass[i,j]*np.log(max(expected[i,j]/flat[i,j],1e-300))
                graph[i,j]=value;graph[j,i]=value
    return graph


class ConditionalModel(ContactModel):
    def __init__(self,data,lengths,settings):
        super().__init__(data,lengths,settings)
        self.pair_ids=self.owners[self.ca]*self.n+self.owners[self.cb]
        self.pair_counts=np.bincount(self.pair_ids,weights=self.counts,minlength=self.n*self.n)
        self.graph=conditional_graph(self.n,self.owners,self.centers,self.lengths,self.ca,self.cb,self.counts,
                                     self.exposure,self.f,self.logf,self.step)
        self.source_windows=np.zeros(2*self.n)
        self.endpoint_training_counts=np.zeros(2*self.n,dtype=np.int64)
        inter=data["u"]!=data["v"]
        for node in range(self.n):
            points=np.r_[data["x"][(data["u"]==node)&inter],data["y"][(data["v"]==node)&inter]]
            reads=np.r_[data["read_id"][(data["u"]==node)&inter],data["read_id"][(data["v"]==node)&inter]]
            for side in (0,1):
                distances=points if side==0 else lengths[node]-points
                if len(points):
                    order=np.argsort(distances);_,ix=np.unique(reads[order],return_index=True)
                    ds=np.sort(distances[order[ix]])
                    w=ds[min(len(ds)-1,self.endpoint_target_molecules-1)]
                else:w=self.maximum_window
                self.source_windows[2*node+side]=min(lengths[node],np.clip(w,2*self.resolution,self.maximum_window))
                self.endpoint_training_counts[2*node+side]=len(np.unique(reads[distances<=self.source_windows[2*node+side]]))
        self.diagnostics["objective"]="Conditional spatial contact likelihood given each atom-pair total; observable zero cells included in normalizers"

    def score(self,layout):
        return float(conditional_score(self.positions(layout),self.ca,self.cb,self.counts,self.exposure,self.pair_ids,self.pair_counts,self.f,self.logf,self.step))

    def profile(self,layout):
        f,logf=self.cell_values(layout)
        z=np.bincount(self.pair_ids,weights=self.exposure*f,minlength=self.n*self.n)
        logz=np.log(np.maximum(z,1e-300))
        return logz,logf-logz[self.pair_ids],self.exposure*f/np.maximum(z[self.pair_ids],1e-300)

    def view(self,data):
        view=super().view(data)
        view["pair_id"]=np.minimum(data["u"],data["v"])*self.n+np.maximum(data["u"],data["v"])
        view["inter"]=(data["u"]!=data["v"]) & (self.bias[view["a"]]>0) & (self.bias[view["b"]]>0)
        view["pair_counts"]=np.bincount(view["pair_id"][view["inter"]],weights=data["weight"][view["inter"]],minlength=self.n*self.n)
        return view

    def compare(self,view,before,after,local=True):
        data=view["data"]
        oldp,newp=self.positions(before),self.positions(after)
        oldz,oldlog,oldprob=self.profile(before)
        newz,newlog,newprob=self.profile(after)
        oldix=np.minimum((np.abs(oldp[view["a"]]-oldp[view["b"]])/self.step).astype(int),len(self.f)-1)
        newix=np.minimum((np.abs(newp[view["a"]]-newp[view["b"]])/self.step).astype(int),len(self.f)-1)
        per_pair=self.logf[newix]-self.logf[oldix]-(newz-oldz)[view["pair_id"]]
        values=np.where(view["inter"],data["weight"]*per_pair,0.)
        variance=view["pair_counts"][self.pair_ids]*np.maximum(oldprob,newprob)*(newlog-oldlog)**2*self.mean_pair_weight
        stats=cluster_stat(values,view["inverse"],view["mass"],0.,float(variance.sum()))
        stats.update(molecules=view["molecules"],expected_difference=0.,objective="conditional_spatial_likelihood")
        if not local:return stats
        oldedges,newedges=base.adjacency(*before),base.adjacency(*after)
        diagnostics=[];endpoint_records=[]
        for label,layout,positions,selected_edges in (("removed",before,oldp,oldedges-newedges),("added",after,newp,newedges-oldedges)):
            order,signs=layout;starts,_=base.layout(*layout,self.lengths)
            for left,right in zip(order[:-1],order[1:]):
                edge=base.edge(left,signs[left],right,signs[right])
                if edge not in selected_edges:continue
                cut=starts[right]-50
                width=float(self.resolution*2)
                ta,tb=positions[self.training_bin_a],positions[self.training_bin_b]
                train_cross=(ta<cut)!=(tb<cut)
                while True:
                    tm=train_cross & (np.abs(ta-cut)<=width) & (np.abs(tb-cut)<=width)
                    if len(np.unique(self.training_read_ids[tm]))>=self.endpoint_target_molecules or width>=self.maximum_window:break
                    width=min(width*2,self.maximum_window)
                a,b=positions[view["a"]],positions[view["b"]]
                mask=((a<cut)!=(b<cut)) & (np.abs(a-cut)<=width) & (np.abs(b-cut)<=width) & view["inter"]
                a,b=positions[self.ca],positions[self.cb]
                cells=((a<cut)!=(b<cut)) & (np.abs(a-cut)<=width) & (np.abs(b-cut)<=width)
                record=cluster_stat(values*mask,view["inverse"],view["mass"],0.,float(variance[cells].sum()))
                record.update(kind=label,edge=list(edge),position_mb=float(cut/1e6),window_bp=width,
                    supporting_molecules=int(len(np.unique(data["read_id"][mask]))),weight=float(data["weight"][mask].sum()))
                # A local safety comparison follows physical source ends across BOTH
                # layouts. Using only old near-cut contacts is a loss-only veto.
                source_mask=np.zeros(len(values),dtype=bool);source_cells=np.zeros(len(self.ca),dtype=bool)
                for endpoint in (2*left+int(signs[left]>0),2*right+int(signs[right]<0)):
                    node,side=divmod(int(endpoint),2);w=self.source_windows[endpoint]
                    dx=data["x"] if side==0 else self.lengths[node]-data["x"]
                    dy=data["y"] if side==0 else self.lengths[node]-data["y"]
                    em=(((data["u"]==node)&(dx<=w))|((data["v"]==node)&(dy<=w))) & view["inter"]
                    cx=self.centers[self.ca] if side==0 else self.lengths[node]-self.centers[self.ca]
                    cy=self.centers[self.cb] if side==0 else self.lengths[node]-self.centers[self.cb]
                    ec=((self.owners[self.ca]==node)&(cx<=w))|((self.owners[self.cb]==node)&(cy<=w))
                    es=cluster_stat(values*em,view["inverse"],view["mass"],0.,float(variance[ec].sum()))
                    es.update(kind=label,endpoint=int(endpoint),window_bp=float(w),supporting_molecules=int(len(np.unique(data["read_id"][em]))))
                    endpoint_records.append(es);source_mask|=em;source_cells|=ec
                fixed_source=cluster_stat(values*source_mask,view["inverse"],view["mass"],0.,float(variance[source_cells].sum()))
                record["near_cut_only_diagnostic"]=dict(record)
                record.update(fixed_source)
                diagnostics.append(record)
        stats["junctions"]=diagnostics
        stats["endpoints"]=endpoint_records
        stats["uninformed_orientation_changes"]=[int(n) for n in self.unobservable if before[1][n]!=after[1][n]]
        return stats
