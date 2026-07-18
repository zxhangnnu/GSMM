from __future__ import annotations

import sys
from pathlib import Path

from cobra import Metabolite, Model, Reaction


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_crossrefs import (
    V02CrossrefSources,
    enrich_v02_crossreferences,
)


def test_exact_crossrefs_add_annotations_without_changing_model_state(
    tmp_path: Path,
) -> None:
    chem_xref = tmp_path / "chem_xref.tsv"
    chem_xref.write_text(
        "# test\n"
        "reactome:R-ALL-123\tMNXM1\twater\n"
        "chebi:15377\tMNXM1\twater\n"
        "kegg.compound:C99999\tMNXM2\tproduct\n"
        "metacyc.compound:META:test-id\tMNXM2\tproduct\n"
        "metacyc.compound:tRNA-Sec\tMNXM2\tlegacy alias\n"
        "bigg.metabolite:obsolete\tMNXM1\tsecondary/obsolete/fantasy identifier\n",
        encoding="utf-8",
    )
    chem_prop = tmp_path / "chem_prop.tsv"
    chem_prop.write_text(
        "MNXM1\twater\tmnx:WATER\tH2O\t0\t18.0\t"
        "InChI=1S/H2O/h1H2\tXLYOFNOQVPJJNP-UHFFFAOYSA-N\tO\n",
        encoding="utf-8",
    )
    reac_xref = tmp_path / "reac_xref.tsv"
    reac_xref.write_text(
        "rhea:12345\tMNXR1\ttest\n"
        "seed.reaction:rxn00001\tMNXR1\ttest\n"
        "kegg.reaction:R99999\tMNXR1\ttest\n"
        "metacyc.reaction:rxn-lower\tMNXR1\tlegacy alias\n",
        encoding="utf-8",
    )
    rhea_xref = tmp_path / "rhea2xrefs.tsv"
    rhea_xref.write_text(
        "RHEA_ID\tDIRECTION\tMASTER_ID\tID\tDB\n"
        "12345\tUN\t12345\tR-HSA-100.5\tREACTOME\n",
        encoding="utf-8",
    )
    pubchem = tmp_path / "pubchem.tsv"
    pubchem.write_text(
        "inchikey\tpubchem_cids\tquery_status\n"
        "XLYOFNOQVPJJNP-UHFFFAOYSA-N\t962;22247451\tmapped\n",
        encoding="utf-8",
    )

    model = Model("toy")
    water = Metabolite("water[c]", formula="H2O", compartment="c")
    product = Metabolite("product[c]", formula="H2O", compartment="c")
    water.annotation = {
        "inchikey": "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
    }
    product.annotation = {
        "biocyc": ["META:test-id", "test-id"],
        "hmdb": "HMDB99999",
        "kegg.compound": ["C99999", "G00001"],
    }
    reaction = Reaction("RXN1", lower_bound=0, upper_bound=1000)
    reaction.add_metabolites({water: -1, product: 1})
    reaction.annotation = {
        "kegg.reaction": "R99999#2",
        "ec-code": "1.1.1.1|2.2.2.2",
    }
    model.add_reactions([reaction])
    before = (reaction.reaction, reaction.bounds, str(reaction.gpr))

    result = enrich_v02_crossreferences(
        model,
        V02CrossrefSources(
            ec_annotation_source=tmp_path / "canonical.xml",
            mnx_chem_prop=chem_prop,
            mnx_chem_xref=chem_xref,
            mnx_reac_xref=reac_xref,
            rhea_xrefs=rhea_xref,
            pubchem_inchikey_cids=pubchem,
        ),
        root=tmp_path,
    )

    assert result["summary"]["status"] == "PASS"
    assert result["summary"]["deleted_entity_counts"] == {
        "reactions": 0,
        "metabolites": 0,
        "genes": 0,
    }
    assert reaction.reaction == before[0]
    assert reaction.bounds == before[1]
    assert str(reaction.gpr) == before[2]
    assert water.annotation["reactome"] == "R-ALL-123"
    assert water.annotation["metanetx.chemical"] == "MNXM1"
    assert product.annotation["metanetx.chemical"] == "MNXM2"
    assert product.annotation["kegg.compound"] == "C99999"
    assert product.annotation["kegg.glycan"] == "G00001"
    assert product.annotation["biocyc"] == "META:test-id"
    assert set(product.annotation["hx308.legacy_biocyc_alias"]) == {
        "tRNA-Sec",
        "test-id",
    }
    assert water.annotation["chebi"] == "CHEBI:15377"
    assert water.annotation["pubchem.compound"] == ["22247451", "962"]
    assert "bigg.metabolite" not in water.annotation
    assert reaction.annotation["rhea"] == "12345"
    assert reaction.annotation["metanetx.reaction"] == "MNXR1"
    assert reaction.annotation["seed.reaction"] == "rxn00001"
    assert reaction.annotation["kegg.reaction"] == "R99999"
    assert reaction.annotation["hx308.legacy_kegg_reaction_variant"] == "R99999#2"
    assert reaction.annotation["hx308.legacy_biocyc_alias"] == "rxn-lower"
    assert reaction.annotation["ec-code"] == ["1.1.1.1", "2.2.2.2"]
    assert reaction.annotation["brenda"] == ["1.1.1.1", "2.2.2.2"]
    assert reaction.annotation["reactome"] == "R-HSA-100"
    assert water.annotation["sbo"] == "SBO:0000247"
    assert reaction.annotation["sbo"] == "SBO:0000176"
    brenda_row = next(
        row for row in result["ledger"] if row["namespace"] == "brenda"
    )
    assert brenda_row["source_path"] == "canonical.xml"
    assert result["summary"]["mnx_metabolite_identity_audit"][
        "exact_unique_mnx_added"
    ] == 1
    assert result["summary"]["annotation_normalization_audit"][
        "filtered_mnxref_biocyc_values_preserved"
    ] == 2


def test_ambiguous_and_conflicting_mnx_identities_are_not_added(
    tmp_path: Path,
) -> None:
    chem_prop = tmp_path / "chem_prop.tsv"
    chem_prop.write_text(
        "MNXM1\ta\tx\tH2O\t0\t18\tx\tAMBIGUOUS-INCHIKEY\tO\n"
        "MNXM2\tb\tx\tH2O\t0\t18\tx\tAMBIGUOUS-INCHIKEY\tO\n",
        encoding="utf-8",
    )
    chem_xref = tmp_path / "chem_xref.tsv"
    chem_xref.write_text(
        "kegg.compound:C00001\tMNXM1\ta\n"
        "chebi:2\tMNXM2\tb\n",
        encoding="utf-8",
    )
    reac_xref = tmp_path / "reac_xref.tsv"
    reac_xref.write_text(
        "kegg.reaction:R00001\tMNXR1\ta\n"
        "rhea:2\tMNXR2\tb\n",
        encoding="utf-8",
    )
    rhea_xref = tmp_path / "rhea2xrefs.tsv"
    rhea_xref.write_text("RHEA_ID\tDIRECTION\tMASTER_ID\tID\tDB\n", encoding="utf-8")
    pubchem = tmp_path / "pubchem.tsv"
    pubchem.write_text(
        "inchikey\tpubchem_cids\tquery_status\n",
        encoding="utf-8",
    )

    model = Model("conflicts")
    ambiguous = Metabolite("ambiguous[c]", compartment="c")
    ambiguous.annotation = {"inchikey": "AMBIGUOUS-INCHIKEY"}
    conflicting = Metabolite("conflicting[c]", compartment="c")
    conflicting.annotation = {
        "kegg.compound": "C00001",
        "chebi": "CHEBI:2",
    }
    reaction = Reaction("RXN_CONFLICT")
    reaction.add_metabolites({ambiguous: -1, conflicting: 1})
    reaction.annotation = {"kegg.reaction": "R00001", "rhea": "2"}
    model.add_reactions([reaction])

    result = enrich_v02_crossreferences(
        model,
        V02CrossrefSources(
            ec_annotation_source=tmp_path / "canonical.xml",
            mnx_chem_prop=chem_prop,
            mnx_chem_xref=chem_xref,
            mnx_reac_xref=reac_xref,
            rhea_xrefs=rhea_xref,
            pubchem_inchikey_cids=pubchem,
        ),
        root=tmp_path,
    )

    assert "metanetx.chemical" not in ambiguous.annotation
    assert "metanetx.chemical" not in conflicting.annotation
    assert "metanetx.reaction" not in reaction.annotation
    assert result["summary"]["mnx_metabolite_identity_audit"][
        "ambiguous_inchikey_not_added"
    ] == 1
    assert result["summary"]["mnx_metabolite_identity_audit"][
        "conflicting_source_xrefs_not_added"
    ] == 1
    assert result["summary"]["mnx_reaction_xref_audit"][
        "conflicting_source_xrefs_not_added"
    ] == 1
