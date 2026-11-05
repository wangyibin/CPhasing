"""Sparse endpoint proposals and bounded search of joint signed rearrangements."""
from itertools import combinations, islice, permutations, product
import time
import numpy as np
from . import layout as base
from .acceptance import acceptance_reasons


def key(layout):
    o,s=layout
    a=tuple((s[o]*(o+1)).tolist())
    b=tuple(-v for v in a[::-1])
    return min(a,b)


def compact_key(layout):
    """Same canonical identity as key(), used only for equality and hashing."""
    o,s=layout
    values=np.asarray(s[o]*(o+1),dtype=np.int32)
    # Unique nonzero signed IDs distinguish both directions at the first item.
    if len(values) and values[0]>-values[-1]:
        values=-values[::-1]
    return values.tobytes()


def align(layout, seed, lengths):
    o,s=layout
    if np.sum(lengths[s != seed[1]]) > np.sum(lengths[s == seed[1]]):
        return o[::-1].copy(),-s
    return o.copy(),s.copy()


def graph_score(layout, graph):
    o,s=layout
    right=2*o[:-1]+(s[o[:-1]]>0)
    left=2*o[1:]+(s[o[1:]]<0)
    return float(graph[right,left].sum())


def reversal_graph_scores(layout, graph, batch=128):
    """Batch every reversal, retaining graph_score's exact edge/sum order."""
    o,s=layout
    n=len(o)
    a,b=np.triu_indices(n)
    keep=~((a==0)&(b==n-1))
    a,b=a[keep],b[keep]
    scores=np.empty(len(a))
    right=2*o+(s[o]>0)
    left=2*o+(s[o]<0)
    forward=graph[right[:-1],left[1:]]
    reverse=graph[left[1:],right[:-1]]
    edge=np.arange(max(0,n-1))[None,:]
    for start in range(0,len(a),batch):
        aa,bb=a[start:start+batch],b[start:start+batch]
        values=np.broadcast_to(forward,(len(aa),len(forward))).copy()
        internal=(edge>=aa[:,None])&(edge<bb[:,None])
        index=aa[:,None]+bb[:,None]-edge-1
        values[internal]=reverse[index[internal]]
        row=np.flatnonzero(aa>0)
        values[row,aa[row]-1]=graph[right[aa[row]-1],right[bb[row]]]
        row=np.flatnonzero(bb<n-1)
        values[row,bb[row]]=graph[left[aa[row]],left[bb[row]+1]]
        scores[start:start+len(aa)]=values.sum(axis=1)
    return a,b,scores


def proposals(layout, graph, shortlist, feasible=None, complete_scan=False):
    o,s=layout
    n=len(o)
    pool={compact_key(layout): (layout,{"kind":"identity"},graph_score(layout,graph))}
    reversals=[]
    complete=[]
    aa,bb,scores=reversal_graph_scores(layout,graph)
    for a,b,score in zip(aa.tolist(),bb.tolist(),scores.tolist()):
        candidate=base.reverse(o,s,a,b)
        reversals.append((score,a,b,candidate))
        if complete_scan:
            complete.append((candidate,{"kind":"reversal","a":a,"b":b,"complete_scan":True}))
    reversals.sort(key=lambda x:x[0],reverse=True)
    # Keep broad single-reversal coverage, then add complete joint layouts.
    for score,a,b,candidate in reversals:
        pool[compact_key(candidate)]=(candidate,{"kind":"reversal","a":a,"b":b},score)
    cuts=sorted({0,n} | {v for _,a,b,_ in reversals[:4] for v in (a,b+1)})
    for a,b,c in combinations(cuts,3):
        for flip_a,flip_b in product((False,True),repeat=2):
            aa,bb=o[a:b].copy(),o[b:c].copy()
            ns=s.copy()
            if flip_a:
                aa=aa[::-1];ns[aa]*=-1
            if flip_b:
                bb=bb[::-1];ns[bb]*=-1
            no=np.r_[o[:a],bb,aa,o[c:]].astype(np.int32)
            candidate=no,ns
            pool[compact_key(candidate)]=(candidate,{"kind":"signed_relocation","cuts":[a,b,c],"flips":[flip_a,flip_b]},graph_score(candidate,graph))
    for first,second in combinations(reversals[:4],2):
        boundaries=sorted({first[1],first[2]+1,second[1],second[2]+1})
        if len(boundaries)<3:
            continue
        pieces=[o[a:b] for a,b in zip(boundaries[:-1],boundaries[1:])]
        for perm in permutations(range(len(pieces))):
            for flips in product((False,True),repeat=len(pieces)):
                ns=s.copy();middle=[]
                for p in perm:
                    part=pieces[p]
                    if flips[p]:
                        part=part[::-1];ns[part]*=-1
                    middle.extend(part)
                no=np.r_[o[:boundaries[0]],middle,o[boundaries[-1]:]].astype(np.int32)
                candidate=no,ns
                pool[compact_key(candidate)]=(candidate,{"kind":"joint_permutation","cuts":boundaries,"permutation":list(perm),"flips":list(flips)},graph_score(candidate,graph))
    ranked=[(candidate,step) for candidate,step,_ in sorted(pool.values(),key=lambda item:item[2],reverse=True)]
    # Include some reversal proposals even when the approximate endpoint graph favors relocations.
    selected=ranked[:shortlist//2] if feasible is not None else ranked[:shortlist]
    if feasible is not None:
        # Keep overlaps with the initial half: deduplication still happens after
        # truncation, exactly as in the exhaustive feasibility pass.
        selected.extend(islice((x for x in ranked if feasible(x[0])),max(0,shortlist-len(selected))))
    selected.extend((candidate,{"kind":"reversal","a":a,"b":b}) for _,a,b,candidate in reversals[:max(4,shortlist//4)])
    unique={compact_key(x[0]):x for x in selected}
    # Reuse the same reversal arrays in the complete scan, retaining the original
    # interval order and step metadata (including duplicate proposal precedence).
    return list(unique.values())+complete,len(pool)


def initial_join_table(layout):
    """Undirected physical endpoints give the same edge identity as adjacency."""
    o,s=layout
    table=np.zeros((2*len(o),2*len(o)),dtype=bool)
    right=2*o[:-1]+(s[o[:-1]]>0)
    left=2*o[1:]+(s[o[1:]]<0)
    table[right,left]=True
    table[left,right]=True
    return table


def new_join_count(layout, table):
    o,s=layout
    right=2*o[:-1]+(s[o[:-1]]>0)
    left=2*o[1:]+(s[o[1:]]<0)
    return int(np.count_nonzero(~table[right,left]))


def search(model, training, validation, initial, settings, decision, confirmation=None):
    start=time.perf_counter()
    initial=initial[0].copy(),initial[1].copy()
    current=initial
    initial_edges=base.adjacency(*initial)
    initial_joins=initial_join_table(initial)
    def feasible(layout):
        if hasattr(model,"feasible"):
            return model.feasible(initial,align(layout,initial,model.lengths),decision["minimum_new_join_molecules"])
        if not hasattr(model,"endpoint_training_counts"):return True
        layout=align(layout,initial,model.lengths)
        if any(layout[1][i]!=initial[1][i] for i in model.unobservable):return False
        for a,sa,b,sb in base.adjacency(*layout)-initial_edges:
            if min(model.endpoint_training_counts[2*a+int(sa>0)],model.endpoint_training_counts[2*b+int(sb<0)])<decision["minimum_new_join_molecules"]:
                return False
        return True
    penalty=decision["complexity_penalty_multiplier"]*np.log(max(model.training_molecules,2))
    def objective(layout, state=None, step=None):
        changed=new_join_count(layout,initial_joins)
        if state is not None and step['kind']=='reversal' and hasattr(model,'score_reversal'):
            score=model.score_reversal(state,layout,step['a'],step['b'])
        else:
            score=model.score(layout)
        return score-penalty*changed
    accepted=[];rejected=[];generated=0;scored=0;residual=[];screened_top=[]
    best_score=objective(current)
    for iteration in range(settings["maximum_rounds"]):
        beam=[(current,[])]
        all_candidates={compact_key(current):(current,[],best_score)}
        for depth in range(settings["joint_depth"]):
            candidates={}
            for state,path in beam:
                choices,count=proposals(state,model.graph,settings["graph_shortlist"],feasible,
                    complete_scan=depth==0 and settings.get("full_reversal_scan",False))
                generated+=count
                for candidate,step in choices:
                    candidate=align(candidate,initial,model.lengths)
                    k=compact_key(candidate)
                    if k in all_candidates:
                        continue
                    score=objective(candidate,state,step);scored+=1
                    candidates[k]=(candidate,path+[step],score)
            all_candidates.update(candidates)
            ranked=sorted(candidates.values(),key=lambda x:x[2],reverse=True)
            safe=list(islice((x for x in ranked if feasible(x[0])),max(1,settings["beam_width"]//2)))
            safe_keys={compact_key(x[0]) for x in safe}
            selected=safe+[x for x in ranked if compact_key(x[0]) not in safe_keys]
            beam=[(layout,path) for layout,path,_ in selected[:settings["beam_width"]]]
            if not beam:
                break
        ranked=sorted(all_candidates.values(),key=lambda x:x[2],reverse=True)
        screened_top=list(islice(({"path":p,"objective_gain":float(s-best_score),"candidate_order":l[0].tolist(),"candidate_signs":l[1].tolist(),
                       "reason":"training endpoint observability or unobservable orientation"}
                      for l,p,s in ranked if s>best_score and not feasible(l)),4))
        ranked=[x for x in ranked if feasible(x[0])]
        # Simple full-score reversals retain a separate training-screen budget.
        # Reject unsupported breakpoint variants using training only, before
        # spending the held-out validation comparison budget on a family.
        simple=[x for x in ranked if len(x[1])==1 and x[1][0]["kind"]=="reversal"]
        compound=[x for x in ranked if not (len(x[1])==1 and x[1][0]["kind"]=="reversal")]
        budget=settings.get("training_finalists",128)
        finalists=simple[:budget//2]+compound[:budget//2]
        chosen=None;round_rejections=[];validated=0
        for candidate,path,score in finalists:
            gain=score-best_score
            if gain<=max(1e-8,abs(best_score)*decision["minimum_relative_gain"]):continue
            # Detailed endpoint audits cannot rescue a failed global gate.
            # Short-circuit those cases without changing acceptance semantics.
            train=model.compare(training,current,candidate,local=False)
            reasons=["training:"+r for r in acceptance_reasons(train,decision)]
            if not reasons:
                train=model.compare(training,current,candidate)
                reasons=["training:"+r for r in acceptance_reasons(train,decision)]
            else:
                train["local_audit_not_run"]="global gate failed"
            cumulative_train=None;cumulative_valid=None;confirm=None;cumulative_confirm=None
            if not reasons and compact_key(current)!=compact_key(initial):
                cumulative_train=model.compare(training,initial,candidate)
                reasons.extend("training_cumulative:"+r for r in acceptance_reasons(cumulative_train,decision))
            valid=None
            if not reasons:
                if validated>=settings["validation_finalists"]:break
                valid=model.compare(validation,current,candidate);validated+=1
                reasons.extend("validation:"+r for r in acceptance_reasons(valid,decision))
                if not reasons and compact_key(current)!=compact_key(initial):
                    cumulative_valid=model.compare(validation,initial,candidate)
                    reasons.extend("validation_cumulative:"+r for r in acceptance_reasons(cumulative_valid,decision))
                if not reasons and confirmation is not None:
                    confirm=model.compare(confirmation,current,candidate)
                    reasons.extend("confirmation:"+r for r in acceptance_reasons(confirm,decision))
                    if not reasons and compact_key(current)!=compact_key(initial):
                        cumulative_confirm=model.compare(confirmation,initial,candidate)
                        reasons.extend("confirmation_cumulative:"+r for r in acceptance_reasons(cumulative_confirm,decision))
            record={"round":iteration+1,"path":path,"objective_gain":float(gain),"training":train,"validation":valid,
                    "cumulative_training":cumulative_train,"cumulative_validation":cumulative_valid,
                    "confirmation":confirm,"cumulative_confirmation":cumulative_confirm,
                    "reasons":sorted(set(reasons)),"candidate_order":candidate[0].tolist(),"candidate_signs":candidate[1].tolist()}
            if reasons:
                round_rejections.append(record);continue
            chosen=candidate,score,record
            break
        rejected.extend(round_rejections)
        if chosen is None:
            residual=round_rejections
            break
        current,best_score,record=chosen
        record.pop("reasons")
        accepted.append(record)
    return current,{"accepted":accepted,"rejected":rejected,"residual":residual,
                    "training_screened_top":screened_top,
                    "candidate_layouts_generated":generated,"full_layouts_scored":scored,
                    "complexity_penalty_per_new_edge":float(penalty),
                    "initial_score":objective(initial),"final_score":best_score,
                    "elapsed_seconds":time.perf_counter()-start,
                    "stopped_at_round_limit":len(accepted)==settings["maximum_rounds"]}
