from gsmm.gpr.aurli1_orthology import (
    DiamondHit,
    classify_aurli1_orthologs,
    expand_aurli1_candidate_expression,
    normalize_aurli1_id,
)


def hit(query, subject, score, *, qcov=90.0, scov=90.0, identity=50.0):
    return DiamondHit(query, subject, identity, 100, 1e-20, score, 110, 110, qcov, scov)


def test_normalize_jgi_identifier():
    assert normalize_aurli1_id("jgi|Aurli1|70089|e_gw1.1.1335.1") == "Aurli1_70089"
    assert normalize_aurli1_id("Aurli1_70089") == "Aurli1_70089"


def test_classifies_rbh_ambiguous_one_way_and_unmapped():
    forward = {
        "Aurli1_1": [hit("Aurli1_1", "A1", 100), hit("Aurli1_1", "A9", 80)],
        "Aurli1_2": [hit("Aurli1_2", "A2", 100), hit("Aurli1_2", "A3", 96)],
        "Aurli1_3": [hit("Aurli1_3", "A4", 100)],
    }
    reverse = {
        "A1": [hit("A1", "Aurli1_1", 100)],
        "A2": [hit("A2", "Aurli1_9", 110)],
        "A3": [hit("A3", "Aurli1_2", 96)],
        "A4": [hit("A4", "Aurli1_8", 110)],
    }
    rows, candidates = classify_aurli1_orthologs(
        ["Aurli1_1", "Aurli1_2", "Aurli1_3", "Aurli1_4"], forward, reverse
    )
    classes = {row["aurli1_gene_id"]: row["classification"] for row in rows}
    assert classes == {
        "Aurli1_1": "rbh", "Aurli1_2": "ambiguous",
        "Aurli1_3": "one_way", "Aurli1_4": "unmapped",
    }
    assert [row["hx_gene_id"] for row in candidates if row["aurli1_gene_id"] == "Aurli1_2"] == ["A2", "A3"]


def test_candidate_expression_keeps_ambiguity_explicit():
    mappings = {
        "Aurli1_1": {"classification": "rbh", "best_hx_gene_id": "A1"},
        "Aurli1_2": {
            "classification": "ambiguous", "best_hx_gene_id": "A2",
            "near_best_hx_gene_ids": "A2;A3",
        },
    }
    expression = expand_aurli1_candidate_expression(
        "Aurli1_1 and Aurli1_2", ["Aurli1_1", "Aurli1_2"], mappings
    )
    assert "RBH_CANDIDATE[Aurli1_1=>A1]" in expression
    assert "AMBIGUOUS_CANDIDATES[Aurli1_2=>A2;A3]" in expression
    assert "A2 or A3" not in expression


def test_candidate_expression_does_not_replace_id_prefixes_twice():
    mappings = {
        "Aurli1_10": {"classification": "rbh", "best_hx_gene_id": "A10"},
        "Aurli1_100": {"classification": "rbh", "best_hx_gene_id": "A100"},
    }
    expression = expand_aurli1_candidate_expression(
        "Aurli1_10 or Aurli1_100", mappings, mappings
    )
    assert expression == "RBH_CANDIDATE[Aurli1_10=>A10] or RBH_CANDIDATE[Aurli1_100=>A100]"
