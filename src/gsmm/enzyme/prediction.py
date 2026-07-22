"""Prepare auditable inputs for sequence/reaction kcat predictors."""

from __future__ import annotations

import csv
from hashlib import sha256
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from Bio import SeqIO
from cobra import Metabolite, Model, Reaction


STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _values(value: object) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str):
        return tuple(part for part in value.split(";") if part)
    if isinstance(value, Iterable):
        return tuple(str(part) for part in value if str(part))
    return (str(value),)


def reaction_side(reaction: Reaction, direction: str, *, substrates: bool) -> tuple[Metabolite, ...]:
    """Return a deterministic, coefficient-sign-defined reaction side."""

    if direction not in {"forward", "reverse"}:
        raise ValueError(f"Unsupported direction: {direction}")
    substrate_sign = -1.0 if direction == "forward" else 1.0
    wanted_sign = substrate_sign if substrates else -substrate_sign
    return tuple(
        sorted(
            (
                metabolite
                for metabolite, coefficient in reaction.metabolites.items()
                if coefficient * wanted_sign > 0
            ),
            key=lambda metabolite: metabolite.id,
        )
    )


def kegg_side(metabolites: Sequence[Metabolite]) -> tuple[str | None, str]:
    """Return TurNuP's semicolon representation and an explicit failure reason."""

    selected = []
    for metabolite in metabolites:
        identifiers = sorted(
            value
            for value in _values(metabolite.annotation.get("kegg.compound"))
            if len(value) == 6 and value[0] in {"C", "D"} and value[1:].isdigit()
        )
        if not identifiers:
            return None, f"missing_kegg_compound:{metabolite.id}"
        selected.append(identifiers[0])
    if not selected:
        return None, "empty_reaction_side"
    return ";".join(selected), "complete"


def turnup_side(
    metabolites: Sequence[Metabolite],
    available_kegg_ids: frozenset[str],
) -> tuple[str | None, str]:
    """Use TurNuP's packaged KEGG structures, with validated InChI fallback."""

    selected = []
    for metabolite in metabolites:
        identifiers = sorted(
            value
            for value in _values(metabolite.annotation.get("kegg.compound"))
            if value in available_kegg_ids
        )
        if identifiers:
            selected.append(identifiers[0])
            continue
        inchis = sorted(_values(metabolite.annotation.get("inchi")))
        if not inchis:
            return None, f"missing_packaged_kegg_or_inchi:{metabolite.id}"
        if not inchis[0].startswith("InChI="):
            return None, f"invalid_inchi:{metabolite.id}"
        selected.append(inchis[0])
    if not selected:
        return None, "empty_reaction_side"
    return ";".join(selected), "complete"


def smiles_side(metabolites: Sequence[Metabolite]) -> tuple[str | None, str]:
    """Convert frozen InChI annotations to CatPred's canonical reactant SMILES."""

    try:
        from rdkit import Chem
    except ImportError as exc:  # pragma: no cover - exercised in opensyn4090
        raise RuntimeError("CatPred input preparation requires RDKit") from exc

    fragments = []
    for metabolite in metabolites:
        inchis = sorted(_values(metabolite.annotation.get("inchi")))
        if not inchis:
            return None, f"missing_inchi:{metabolite.id}"
        molecule = Chem.MolFromInchi(inchis[0])
        if molecule is None:
            return None, f"invalid_inchi:{metabolite.id}"
        fragments.extend(Chem.MolToSmiles(molecule).split("."))
    if not fragments:
        return None, "empty_reaction_side"
    return ".".join(sorted(fragments)), "complete"


def load_sequences(path: str | Path) -> dict[str, str]:
    return {
        record.id: str(record.seq).rstrip("*").upper()
        for record in SeqIO.parse(path, "fasta")
    }


def read_tsv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def prepare_prediction_inputs(
    model: Model,
    parameter_rows: Sequence[Mapping[str, str]],
    sequences: Mapping[str, str],
    turnup_kegg_ids: frozenset[str] | None = None,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    """Build CatPred/TurNuP inputs without treating inapplicable rows as predictions."""

    catpred_rows: list[dict[str, object]] = []
    turnup_rows: list[dict[str, object]] = []
    applicability_rows: list[dict[str, object]] = []
    for row in parameter_rows:
        if row["source_category"] != "provisional_biochemical_default":
            continue
        genes = tuple(part for part in row["genes"].split(";") if part)
        prediction_id = (
            f"{row['base_reaction_id']}:{row['direction']}:"
            f"E{int(row['enzyme_index']):03d}"
        )
        common = {
            "prediction_id": prediction_id,
            "base_reaction_id": row["base_reaction_id"],
            "direction": row["direction"],
            "enzyme_index": int(row["enzyme_index"]),
            "genes": ";".join(genes),
            "sequence_length_aa": "",
            "sequence_sha256": "",
            "catpred_chemical_input_sha256": "",
            "turnup_chemical_input_sha256": "",
        }
        if len(genes) != 1:
            reason = "unsupported_multisubunit_complex"
            applicability_rows.append(
                {
                    **common,
                    "turnup_status": "not_applicable",
                    "turnup_reason": reason,
                    "catpred_status": "not_applicable",
                    "catpred_reason": reason,
                }
            )
            continue
        gene = genes[0]
        sequence = sequences.get(gene, "")
        if not sequence:
            reason = "missing_protein_sequence"
            applicability_rows.append(
                {
                    **common,
                    "turnup_status": "blocked",
                    "turnup_reason": reason,
                    "catpred_status": "blocked",
                    "catpred_reason": reason,
                }
            )
            continue
        if not set(sequence).issubset(STANDARD_AMINO_ACIDS):
            reason = "nonstandard_amino_acid_sequence"
            applicability_rows.append(
                {
                    **common,
                    "turnup_status": "not_applicable",
                    "turnup_reason": reason,
                    "catpred_status": "not_applicable",
                    "catpred_reason": reason,
                }
            )
            continue
        common["sequence_length_aa"] = len(sequence)
        sequence_digest = sha256(sequence.encode("ascii")).hexdigest()
        common["sequence_sha256"] = sequence_digest

        reaction = model.reactions.get_by_id(row["base_reaction_id"])
        substrates = reaction_side(reaction, row["direction"], substrates=True)
        products = reaction_side(reaction, row["direction"], substrates=False)
        if turnup_kegg_ids is None:
            substrate_kegg, substrate_kegg_reason = kegg_side(substrates)
            product_kegg, product_kegg_reason = kegg_side(products)
        else:
            substrate_kegg, substrate_kegg_reason = turnup_side(
                substrates, turnup_kegg_ids
            )
            product_kegg, product_kegg_reason = turnup_side(products, turnup_kegg_ids)
        turnup_reason = (
            "complete"
            if substrate_kegg is not None and product_kegg is not None
            else substrate_kegg_reason
            if substrate_kegg is None
            else product_kegg_reason
        )
        reactant_smiles, catpred_reason = smiles_side(substrates)
        turnup_chemical_digest = (
            sha256(
                f"substrates={substrate_kegg}\nproducts={product_kegg}".encode(
                    "utf-8"
                )
            ).hexdigest()
            if turnup_reason == "complete"
            else ""
        )
        catpred_chemical_digest = (
            sha256(f"SMILES={reactant_smiles}".encode("utf-8")).hexdigest()
            if catpred_reason == "complete"
            else ""
        )
        if turnup_reason == "complete":
            turnup_rows.append(
                {
                    **common,
                    "gene_id": gene,
                    "chemical_input_sha256": turnup_chemical_digest,
                    "substrates": substrate_kegg,
                    "products": product_kegg,
                    "sequence": sequence,
                    "turnup_sequence_truncated": len(sequence) > 1022,
                }
            )
        if catpred_reason == "complete":
            catpred_rows.append(
                {
                    **common,
                    "gene_id": gene,
                    "chemical_input_sha256": catpred_chemical_digest,
                    "SMILES": reactant_smiles,
                    "sequence": sequence,
                    "pdbpath": f"{gene}.pdb",
                }
            )
        applicability_rows.append(
            {
                **common,
                "catpred_chemical_input_sha256": catpred_chemical_digest,
                "turnup_chemical_input_sha256": turnup_chemical_digest,
                "turnup_status": "ready" if turnup_reason == "complete" else "not_applicable",
                "turnup_reason": turnup_reason,
                "catpred_status": "ready" if catpred_reason == "complete" else "not_applicable",
                "catpred_reason": catpred_reason,
            }
        )
    return catpred_rows, turnup_rows, applicability_rows
