"""Frozen exhaustive ranking oracle for bounded-scan regression tests.

The original search policy is intentionally independent of lazy heap ranking.
Proposal/scoring/acceptance primitives remain the production implementations.
"""
from itertools import islice
import time
import numpy as np
from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.acceptance import acceptance_reasons
from cphasing.algorithms.inversion.joint_search import (
    compact_key, align, proposals, initial_join_table, new_join_count,
)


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
