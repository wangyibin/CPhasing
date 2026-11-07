"""Shared, chromosome-independent settings of the regional prototype."""
from copy import deepcopy
from statistics import NormalDist


DEFAULTS = {
    "model": {
        "resolution_bp": 250000,
        "distance_table_step_bp": 5000,
        "minimum_endpoint_window_bp": 250000,
        "maximum_endpoint_window_bp": 5000000,
        "endpoint_target_molecules": 100,
    },
    "search": {
        "graph_shortlist": 48,
        "beam_width": 4,
        "joint_depth": 2,
        "maximum_rounds": 5,
        "validation_finalists": 8,
        "full_reversal_scan": True,
        "training_finalists": 128,
    },
    "decision": {
        "minimum_global_z": 3.9500802337461303,
        "minimum_shape_z": 1.0,
        "local_damage_z": 3.0,
        "minimum_new_join_molecules": 10,
        "minimum_relative_gain": 0.0001,
        "complexity_penalty_multiplier": 0.5,
        "minimum_context_bridge_z": 0.0,
        "context_side_policy": "damage_veto",
        "joint_bridge_shape_policy": "damage_veto",
        "family_alpha": 0.05,
    },
}


def settings_for(group_count):
    settings = deepcopy(DEFAULTS)
    search = settings["search"]
    comparisons = max(1, group_count * search["maximum_rounds"] * search["validation_finalists"])
    decision = settings["decision"]
    decision["validation_comparison_budget"] = comparisons
    decision["minimum_global_z"] = max(
        decision["minimum_global_z"],
        NormalDist().inv_cdf(1.0 - decision["family_alpha"] / comparisons),
    )
    return settings
