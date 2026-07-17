from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.reaction_mapping.mnxref import (  # noqa: E402
    DIRECTION_DISCLAIMER,
    crosscheck_reaction,
    load_chemical_properties,
    load_mnxref_resources,
    load_reaction_properties,
    parse_undirected_equation,
    resolve_exact_xrefs,
)


def write(path: Path, value: str) -> Path:
    path.write_text(value, encoding="utf-8")
    return path


def fixture_files(tmp_path: Path) -> dict[str, Path]:
    return {
        "chem_xref": write(
            tmp_path / "chem_xref.tsv",
            "### comment\n"
            "#source\tMNX_ID\tdescription\n"
            "kegg.compound:C00001\tMNXM1\twater\n"
            "kegg.compound:C00002\tMNXM2\tATP\n"
            "kegg.compound:C00008\tMNXM3\tADP\n"
            "kegg.compound:C99999\tMNXM999\tunrequested\n",
        ),
        "chem_prop": write(
            tmp_path / "chem_prop.tsv",
            "#MNX_ID\tname\treference\tformula\tcharge\tmass\n"
            "MNXM1\tH2O\tchebi:15377\tH2O\t0\t18.0\n"
            "MNXM2\tATP\tchebi:15422\tC10H16N5O13P3\t-4\t507.2\n"
            "MNXM3\tADP\tchebi:16761\tC10H15N5O10P2\t-3\t427.2\n"
            "MNXM999\tunused\tmnx:unused\tX\t0\t0\n",
        ),
        "reac_xref": write(
            tmp_path / "reac_xref.tsv",
            "#source\tMNX_ID\tdescription\n"
            "kegg.reaction:R00001\tMNXR1\thydrolysis\n"
            "kegg.reaction:R99999\tMNXR999\tunrequested\n",
        ),
        "reac_prop": write(
            tmp_path / "reac_prop.tsv",
            "#MNX_ID\tequation\treference\tEC\tbalanced\ttransport\n"
            "MNXR1\t1 MNXM2@MNXD1 + 1 MNXM1@MNXD1 = 1 MNXM3@MNXD1\t"
            "rhea:1\t3.6.1.3\tB\t\n"
            "MNXR999\t1 MNXM999@MNXD1 = 1 MNXM999@MNXD2\tmnx:x\t\tB\tT\n",
        ),
    }


def test_xref_reader_streams_comments_and_retains_only_requested_ids(tmp_path: Path) -> None:
    files = fixture_files(tmp_path)
    result = resolve_exact_xrefs(
        files["chem_xref"],
        ["kegg.compound:C00001", "kegg.compound:C40404"],
    )

    assert set(result) == {"kegg.compound:C00001", "kegg.compound:C40404"}
    assert result["kegg.compound:C00001"].mnx_id == "MNXM1"
    assert result["kegg.compound:C40404"].status == "missing"


def test_split_and_merge_xrefs_remain_ambiguous(tmp_path: Path) -> None:
    path = write(
        tmp_path / "xref.tsv",
        "# comment\n"
        "db:split\tMNX1\tone\n"
        "db:split\tMNX2\ttwo\n"
        "db:merge-a\tMNX3\tthree\n"
        "db:merge-b\tMNX3\tthree alias\n",
    )
    result = resolve_exact_xrefs(
        path, ["db:split", "db:merge-a", "db:merge-b"]
    )

    assert result["db:split"].status == "ambiguous_split"
    assert result["db:split"].mnx_id is None
    assert result["db:merge-a"].status == "ambiguous_merge"
    assert result["db:merge-b"].mnx_id is None


def test_reaction_and_chemical_properties_are_parsed_exactly(tmp_path: Path) -> None:
    files = fixture_files(tmp_path)
    reactions = load_reaction_properties(files["reac_prop"], ["MNXR1", "MNXR999"])
    chemicals = load_chemical_properties(files["chem_prop"], ["MNXM2"])

    reaction = reactions["MNXR1"]
    assert reaction.equation_is_undirected is True
    assert reaction.balanced is True
    assert reaction.transport is False
    assert reaction.ec_codes == ("3.6.1.3",)
    assert reaction.terms is not None
    assert reaction.terms[0].coefficient == Fraction(-1)
    assert reaction.terms[0].compound_id == "MNXM2"
    assert reactions["MNXR999"].transport is True
    assert chemicals["MNXM2"].formula == "C10H16N5O13P3"
    assert chemicals["MNXM2"].charge == -4


def test_symbolic_equation_is_not_forced_into_exact_stoichiometry() -> None:
    terms, status = parse_undirected_equation(
        "(n) MNXM1@MNXD1 = (n-1) MNXM1@MNXD1"
    )
    assert terms is None
    assert status == "symbolic_coefficient"


def test_crosscheck_matches_only_undirected_exact_one_to_one_chemistry(tmp_path: Path) -> None:
    files = fixture_files(tmp_path)
    resources = load_mnxref_resources(
        chem_xref_path=files["chem_xref"],
        chem_prop_path=files["chem_prop"],
        reac_xref_path=files["reac_xref"],
        reac_prop_path=files["reac_prop"],
        reaction_external_ids=["kegg.reaction:R00001"],
        chemical_external_ids=[
            "kegg.compound:C00001",
            "kegg.compound:C00002",
            "kegg.compound:C00008",
        ],
    )
    # Reversed and scaled remains the same undirected chemistry.
    evidence = crosscheck_reaction(
        resources,
        "kegg.reaction:R00001",
        [
            (-2, "kegg.compound:C00008", "c"),
            (2, "kegg.compound:C00002", "c"),
            (2, "kegg.compound:C00001", "c"),
        ],
    )

    assert evidence.equation_match is True
    assert evidence.state == "exact_undirected_chemistry_match"
    assert evidence.balanced is True
    assert evidence.direction_supported is False
    assert evidence.direction_note == DIRECTION_DISCLAIMER


def test_transport_is_evidence_only_until_compartments_are_crosswalked(tmp_path: Path) -> None:
    files = fixture_files(tmp_path)
    resources = load_mnxref_resources(
        chem_xref_path=files["chem_xref"],
        chem_prop_path=files["chem_prop"],
        reac_xref_path=files["reac_xref"],
        reac_prop_path=files["reac_prop"],
        reaction_external_ids=["kegg.reaction:R99999"],
        chemical_external_ids=["kegg.compound:C99999"],
    )
    evidence = crosscheck_reaction(
        resources,
        "kegg.reaction:R99999",
        [
            (-1, "kegg.compound:C99999", "c"),
            (1, "kegg.compound:C99999", "e"),
        ],
    )

    assert evidence.transport is True
    assert evidence.equation_match is None
    assert evidence.state == "transport_requires_explicit_compartment_crosswalk"
    assert evidence.direction_supported is False
