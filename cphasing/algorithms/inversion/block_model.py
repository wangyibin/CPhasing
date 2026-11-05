"""Audit physical block contexts without inventing evidence for missing atoms.

An unobserved atom may follow a rigid reversal only when every physical
adjacency incident on it is unchanged. Weak endpoint evidence can borrow a
bounded context ONLY along adjacency chains retained in both layouts. All
context windows are chosen using training molecules, then frozen for every
pool. Informative original endpoints retain their original damage veto.
"""
import numpy as np
from .concordance_model import ConcordanceModel
from .contact_model import cluster_stat
from . import layout as base


def incident_edges(layout, node):
    return {e for e in base.adjacency(*layout) if e[0]==node or e[2]==node}


def context_bounds(before, after, lengths, cut_rank, maximum):
    """Walk away from a new junction, stopping before any other altered join."""
    order,signs=after
    old=base.adjacency(*before)
    starts,_=base.layout(*after,lengths)
    left,right=cut_rank,cut_rank+1
    while left>0 and base.edge(order[left-1],signs[order[left-1]],order[left],signs[order[left]]) in old:
        left-=1
    while right<len(order)-1 and base.edge(order[right],signs[order[right]],order[right+1],signs[order[right+1]]) in old:
        right+=1
    cut=starts[order[cut_rank+1]]-50
    return float(cut),float(max(starts[order[left]],cut-maximum)),float(min(starts[order[right]]+lengths[order[right]],cut+maximum))


class BlockModel(ConcordanceModel):
    def __init__(self,data,lengths,settings):
        super().__init__(data,lengths,settings)
        self.training_data=data
        self.context_cache={}
        self.diagnostics["objective"]="Complete abundance score; shape and distance confirmation; retained-chain endpoint contexts"

    def carried_missing(self,before,after):
        carried=[];unsupported=[]
        for node in self.unobservable:
            if before[1][node]==after[1][node]:continue
            (carried if incident_edges(before,node)==incident_edges(after,node) else unsupported).append(int(node))
        return carried,unsupported

    def feasible(self,before,after,minimum):
        # A weak atom cannot kill a whole supported block at the proposal stage.
        # Its actual source-end/retained-context evidence is checked at acceptance.
        return not self.carried_missing(before,after)[1]

    def contexts(self,before,after):
        cache_key=(tuple(before[0]),tuple(before[1]),tuple(after[0]),tuple(after[1]))
        if cache_key in self.context_cache:return self.context_cache[cache_key]
        order,signs=after;new=base.adjacency(*after)-base.adjacency(*before)
        ta=base.positions(*after,self.lengths,self.training_data["u"],self.training_data["x"])
        tb=base.positions(*after,self.lengths,self.training_data["v"],self.training_data["y"])
        inter=self.training_data["u"]!=self.training_data["v"]
        rows=[]
        for rank,(a,b) in enumerate(zip(order[:-1],order[1:])):
            edge=base.edge(a,signs[a],b,signs[b])
            if edge not in new:continue
            cut,lo,hi=context_bounds(before,after,self.lengths,rank,self.maximum_window)
            width=float(2*self.resolution)
            while True:
                low,high=max(lo,cut-width),min(hi,cut+width)
                left_a=(ta>=low)&(ta<cut);left_b=(tb>=low)&(tb<cut)
                right_a=(ta>=cut)&(ta<=high);right_b=(tb>=cut)&(tb<=high)
                cross=((left_a&right_b)|(left_b&right_a))&inter
                if len(np.unique(self.training_data["read_id"][cross]))>=self.endpoint_target_molecules or width>=self.maximum_window:break
                width=min(width*2,self.maximum_window)
            rows.append({"edge":list(edge),"endpoints":[int(2*a+(signs[a]>0)),int(2*b+(signs[b]<0))],
                         "cut_bp":cut,"left_bp":low,"right_bp":high,"window_bp":width})
        self.context_cache[cache_key]=rows
        return rows

    def compare(self,view,before,after,local=True):
        result=super().compare(view,before,after,local)
        if not local:return result
        carried,unsupported=self.carried_missing(before,after)
        result["rigidly_carried_missing_atoms"]=carried
        result["uninformed_orientation_changes"]=unsupported
        result["unresolved_boundary_endpoints"]=[e["endpoint"] for e in result["endpoints"] if e["kind"]=="added" and e["supporting_molecules"]<10]
        result["block_contexts"]=[]
        if not (base.adjacency(*after)-base.adjacency(*before)):return result
        data=view["data"];shape=self.shape
        oldp,newp=self.positions(before),self.positions(after)
        oldz,oldlog,oldprob=shape.profile(before);newz,newlog,newprob=shape.profile(after)
        oldix=np.minimum((np.abs(oldp[view["a"]]-oldp[view["b"]])/self.step).astype(int),len(self.f)-1)
        newix=np.minimum((np.abs(newp[view["a"]]-newp[view["b"]])/self.step).astype(int),len(self.f)-1)
        values=np.where(view["inter"],data["weight"]*(self.logf[newix]-self.logf[oldix]-(newz-oldz)[view["pair_id"]]),0.)
        variance=view["pair_counts"][shape.pair_ids]*np.maximum(oldprob,newprob)*(newlog-oldlog)**2*self.mean_pair_weight
        pa=base.positions(*after,self.lengths,data["u"],data["x"]);pb=base.positions(*after,self.lengths,data["v"],data["y"])
        ca,cb=newp[self.ca],newp[self.cb]
        def stat(mask,cells):
            mask=mask&view["inter"]
            q=cluster_stat(values*mask,view["inverse"],view["mass"],0.,float(variance[cells].sum()))
            q["supporting_molecules"]=int(len(np.unique(data["read_id"][mask])))
            return q
        for definition in self.contexts(before,after):
            cut,lo,hi=definition["cut_bp"],definition["left_bp"],definition["right_bp"]
            la,lb=(pa>=lo)&(pa<cut),(pb>=lo)&(pb<cut)
            ra,rb=(pa>=cut)&(pa<=hi),(pb>=cut)&(pb<=hi)
            cl,dl=(ca>=lo)&(ca<cut),(cb>=lo)&(cb<cut)
            cr,dr=(ca>=cut)&(ca<=hi),(cb>=cut)&(cb<=hi)
            q=dict(definition)
            q["sides"]=[stat(la|lb,cl|dl),stat(ra|rb,cr|dr)]
            q["bridge"]=stat((la&rb)|(lb&ra),(cl&dr)|(dl&cr))
            result["block_contexts"].append(q)
        return result
