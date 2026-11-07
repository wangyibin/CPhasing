"""One policy for search, third-pool selection, and perturbation benchmarks."""
from math import isfinite


JOINT_BRIDGE_POLICY = 'joint_bridge_v1'


def acceptance_reasons(result, decision):
    reasons=[]
    minimum=decision["minimum_new_join_molecules"]
    if result["z"]<decision["minimum_global_z"]:reasons.append("global_gain_uncertain")
    # Historical configs used the abundance threshold for shape as well.
    shape_minimum=decision.get("minimum_shape_z",decision["minimum_global_z"])
    if result.get("conditional_shape",{}).get("z",float("inf"))<shape_minimum:reasons.append("direction_shape_uncertain")
    if result.get("broad_distance",{}).get("gain",0.)<0:reasons.append("broad_contact_distance_worse")
    if result.get("uninformed_orientation_changes"):reasons.append("unobservable_orientation")
    supported=set()
    rescued=False
    for context in result.get("block_contexts",[]):
        enough=all(s["supporting_molecules"]>=minimum for s in context["sides"])
        bridge=context["bridge"]
        enough=enough and bridge["supporting_molecules"]>=minimum
        abundance=context.get("source_cell_abundance",{})
        abundance_z=abundance.get("z",float("-inf"))
        if (result.get("bridge_policy")==JOINT_BRIDGE_POLICY
                and bridge["z"]<=decision.get("minimum_context_bridge_z",0.)
                and isfinite(abundance_z) and abundance_z>=decision["minimum_global_z"]):
            # Do not replace the original diagnostic or waive its coverage.
            bridge=abundance
            enough=enough and bridge["supporting_molecules"]>=minimum
            rescued=True
        positive=bridge["z"]>decision.get("minimum_context_bridge_z",0.)
        undamaged=all(s["z"]>=-decision["local_damage_z"] for s in context["sides"])
        if decision.get("context_side_policy")=="damage_veto":
            # Retained flanks need coverage and no significant damage; they may
            # be unchanged. Positive evidence belongs to the new bridge and the
            # complete orientation test, not to every retained region.
            positive=positive and undamaged
        else:
            positive=positive and all(s["z"]>=decision.get("minimum_context_side_z",2.) for s in context["sides"])
        if enough and positive and undamaged:
            supported.update(context["endpoints"])
        else:
            reasons.append("block_context_unresolved_or_damaged")
    if rescued:
        joint_z=result.get("joint_bridge_shape",{}).get("z",float("-inf"))
        # Strong abundance may resolve a sparse bridge, provided its joint
        # shape excludes significant damage in every evidence pool. Historical
        # configs without this policy retain the original positive-shape gate.
        if decision.get("joint_bridge_shape_policy")=="damage_veto":
            if not isfinite(joint_z) or joint_z< -decision["local_damage_z"]:
                reasons.append("joint_bridge_shape_damaged_or_unresolved")
        elif not isfinite(joint_z) or joint_z<=decision.get("minimum_context_bridge_z",0.):
            reasons.append("joint_bridge_shape_not_positive")
    for e in result.get("endpoints",[]):
        if e["kind"]=="added" and e["supporting_molecules"]<minimum and e["endpoint"] not in supported:
            reasons.append("source_endpoint_unresolved")
        if e["supporting_molecules"]>=minimum and e["z"]< -decision["local_damage_z"]:
            reasons.append("source_endpoint_net_damage")
    for j in result.get("junctions",[]):
        if j["kind"]=="added" and j["supporting_molecules"]<minimum:
            reasons.append("new_join_unresolved")
        if j["supporting_molecules"]>=minimum and j["z"]< -decision["local_damage_z"]:
            reasons.append("local_net_damage")
    return sorted(set(reasons))
