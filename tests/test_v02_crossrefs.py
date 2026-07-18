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
        "bigg.metabolite:obsolete\tMNXM1\tsecondary/obsolete/fantasy identifier\n",
        encoding="utf-8",
    )
    reac_xref = tmp_path / "reac_xref.tsv"
    reac_xref.write_text(
        "rhea:12345\tMNXR1\ttest\n"
        "seed.reaction:rxn00001\tMNXR1\ttest\n",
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
        "metanetx.chemical": "MNXM1",
        "inchikey": "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
    }
    reaction = Reaction("RXN1", lower_bound=0, upper_bound=1000)
    reaction.add_metabolites({water: -1, product: 1})
    reaction.annotation = {
        "metanetx.reaction": "MNXR1",
        "ec-code": "1.1.1.1",
    }
    model.add_reactions([reaction])
    before = (reaction.reaction, reaction.bounds, str(reaction.gpr))

    result = enrich_v02_crossreferences(
        model,
        V02CrossrefSources(
            ec_annotation_source=tmp_path / "canonical.xml",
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
    assert water.annotation["chebi"] == "CHEBI:15377"
    assert water.annotation["pubchem.compound"] == ["22247451", "962"]
    assert "bigg.metabolite" not in water.annotation
    assert reaction.annotation["rhea"] == "12345"
    assert reaction.annotation["seed.reaction"] == "rxn00001"
    assert reaction.annotation["brenda"] == "1.1.1.1"
    assert reaction.annotation["reactome"] == "R-HSA-100"
    assert water.annotation["sbo"] == "SBO:0000247"
    assert reaction.annotation["sbo"] == "SBO:0000176"
    brenda_row = next(
        row for row in result["ledger"] if row["namespace"] == "brenda"
    )
    assert brenda_row["source_path"] == "canonical.xml"
