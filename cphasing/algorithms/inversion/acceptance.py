"""One policy for search, third-pool selection, and perturbation benchmarks."""


def acceptance_reasons(result, decision):
    reasons=[]
    minimum=decision["minimum_new_join_molecules"]
    if result["z"]<decision["minimum_global_z"]:reasons.append("global_gain_uncertain")
    if result.get("conditional_shape",{}).get("z",float("inf"))<decision["minimum_global_z"]:reasons.append("direction_shape_uncertain")
    if result.get("broad_distance",{}).get("gain",0.)<0:reasons.append("broad_contact_distance_worse")
    if result.get("uninformed_orientation_changes"):reasons.append("unobservable_orientation")
    supported=set()
    for context in result.get("block_contexts",[]):
        enough=all(s["supporting_molecules"]>=minimum for s in context["sides"])
        bridge=context["bridge"]
        enough=enough and bridge["supporting_molecules"]>=minimum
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
