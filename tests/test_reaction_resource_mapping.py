import csv
from pathlib import Path

from gsmm.reaction_mapping.resources import (
    classify_lipid_pathways,
    classify_tc_mechanism,
    load_modelseed_reactions,
    load_rhea_records,
    load_rhea_xrefs,
    load_tcdb_records,
)


def test_rhea_record_and_xref_parsing(tmp_path: Path):
    records = tmp_path / "rhea.txt"
    records.write_text("ENTRY       RHEA:10000\nDEFINITION  A = B\nEQUATION    CHEBI:1 = CHEBI:2\n///\n")
    xrefs = tmp_path / "xref.tsv"
    xrefs.write_text("RHEA_ID\tDIRECTION\tMASTER_ID\tID\n10003\tBI\t10000\tR00001\n")
    assert load_rhea_records(records)["10000"]["EQUATION"] == "CHEBI:1 = CHEBI:2"
    assert load_rhea_xrefs(xrefs)["R00001"][0]["DIRECTION"] == "BI"


def test_modelseed_aliases_are_indexed_without_changing_direction(tmp_path: Path):
    path = tmp_path / "reaction_00.tsv"
    fields = ["id", "equation", "reversibility", "aliases", "ec_numbers"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerow({"id": "rxn1", "equation": "A => B", "reversibility": ">", "aliases": "KEGG: R00001|Rhea: 10000; 10003", "ec_numbers": "1.2.3.4"})
    index = load_modelseed_reactions([path])
    assert index["KEGG"]["R00001"][0]["reversibility"] == ">"
    assert index["Rhea"]["10000"][0]["id"] == "rxn1"


def test_tcdb_parsing_and_classification(tmp_path: Path):
    path = tmp_path / "tcdb.faa"
    path.write_text(">gnl|TC-DB|P12345|2.A.1.1.1 Sugar porter\nMPEPTIDE\n>gnl|TC-DB|Q9XXX|9.B.1.1.1 Unknown\nMPEP\n")
    records = load_tcdb_records(path)
    assert records["P12345"][0]["tcid"] == "2.A.1.1.1"
    assert classify_tc_mechanism("2.A.1.1.1") == ("secondary_carrier", "B")
    assert classify_tc_mechanism("9.B.1.1.1")[1] == "C"


def test_lipid_rules_keep_pufa_overall_and_module_scope():
    hits = classify_lipid_pathways("Polyunsaturated fatty acid synthase subunit A ORF-A KOG1202")
    categories = {hit["category"] for hit in hits}
    assert "pufa_synthase_pks" in categories
    assert "type_i_fas" not in categories
    assert next(hit for hit in hits if hit["category"] == "pufa_synthase_pks")["representation"] == "overall_complex_and_module_evidence"
