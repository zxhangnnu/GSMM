from gsmm.enzyme.tasks import translate_task_bindings


def test_task_translation_uses_direction_capacity_arms():
    binding = {
        "model_scope": "base",
        "task_id": "T1",
        "target_type": "reaction",
        "target_ids": "R1",
        "condition_bounds": "R1=-5,10;EX_a=-1,1000",
        "required_reaction_ids": "R1;R2",
        "required_reverse_reaction_ids": "R1",
        "forbidden_reaction_ids": "R1;R3",
        "forbidden_uptake_ids": "",
        "net_product_ids": "",
        "carbon_recovery_rule": "",
        "mapping_status": "ready",
        "notes": "reviewed binding.",
    }
    crosswalk = [
        {
            "base_reaction_id": "R1",
            "direction": "forward",
            "capacity_reaction_id": "arm_R1_forward",
        },
        {
            "base_reaction_id": "R1",
            "direction": "reverse",
            "capacity_reaction_id": "arm_R1_reverse",
        },
    ]
    rows = translate_task_bindings(
        [binding], crosswalk, source_scope="base", target_scope="ec"
    )
    row = rows[0]
    assert row["model_scope"] == "ec"
    assert row["target_ids"] == "arm_R1_forward"
    assert row["condition_bounds"] == (
        "arm_R1_forward=0,10;arm_R1_reverse=0,5;EX_a=-1,1000"
    )
    assert row["required_reaction_ids"] == "arm_R1_forward;R2;arm_R1_reverse"
    assert row["required_reverse_reaction_ids"] == ""
    assert row["forbidden_reaction_ids"] == "arm_R1_forward;arm_R1_reverse;R3"


def test_task_translation_can_normalize_fixed_exchange_for_topology_test():
    binding = {
        "model_scope": "base",
        "task_id": "T1",
        "target_type": "metabolite",
        "target_ids": "ac[c]",
        "condition_bounds": "EX_c160_e=-1,-1;EX_o2_e=-20,1000",
        "required_reaction_ids": "",
        "required_reverse_reaction_ids": "",
        "forbidden_reaction_ids": "",
        "forbidden_uptake_ids": "",
        "net_product_ids": "ac[c]",
        "carbon_recovery_rule": "",
        "mapping_status": "ready",
        "notes": "topology.",
    }
    row = translate_task_bindings(
        [binding],
        [],
        source_scope="base",
        target_scope="ec",
        fixed_exchange_uptake_rate=1e-4,
    )[0]
    assert row["condition_bounds"] == "EX_c160_e=-0.0001,-0.0001;EX_o2_e=-20,1000"
