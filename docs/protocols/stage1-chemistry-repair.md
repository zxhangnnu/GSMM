# HX-308 Stage 1.1 reaction-chemistry repair

## Purpose

Stage 1 initially retained 1,058 zero-bound reactions as auditable GENRE
candidates. This repair loop treats zero bounds as containment, not completion:
every reaction receives an explicit chemistry decision, while only reactions
that pass chemistry, identity, compartment, duplicate, GPR, direction and
network-safety gates may enter the simulation-ready GEM.

This branch depends on the Stage 1 reconstruction commit `06a9026`; it does not
retroactively rewrite the raw reference models.

## Input audit

The 1,058 disabled reactions comprise 581 iCS1079 reactions, 450 iCY1170_DHA
reactions and 27 ModelSEED-backed external reactions. There are 852 internal,
160 transport and 46 boundary reactions. MEMOTE reported mass-balance failures
for 318 disabled reactions and charge-balance failures for 265, with 64 in both
sets. A separate identity audit found 119 reactions affected by missing formula
metadata, 125 reactions using generalized/R-group formulas, and 27 reactions
using legacy fractional lipid formulas. Fractional lipid pool formulas are not
restored as FBC chemical formulas.

The dominant problem is metabolite identity reconciliation: 980 of 1,031
reference-derived disabled reactions use isolated `ics_` or `icy_` metabolites
created after formula/charge conflicts. The repair process therefore replaces a
whole reaction transactionally; it never edits a shared metabolite formula in
place.

## Evidence and database policy

Evidence is evaluated per property rather than by one global database rank.

1. Reaction chemistry and participant identity: Rhea 141 with synchronized
   ChEBI is the primary authority. Exact ChEBI, KEGG or BiGG identifiers are
   required; name-only joins are forbidden.
2. ModelSEED v1.1.2 supplies balanced model-ready equations, formula/charge,
   aliases and a direction prior. Only current `OK` records are eligible.
3. MNXref 4.5 is an independent crosswalk and undirected-equation check. Split
   and merge mappings remain ambiguous, and MNXref never supplies direction.
4. KEGG supports KO/reaction/compound mapping but its reaction equation is not
   direction evidence.
5. MetaCyc bulk data are not fetched without a project license. Public IDs
   carried by Rhea/MNXref may be retained for manual review.

Rhea 141 participant/pH mappings and MNXref 4.5 were frozen on 2026-07-17 by
`scripts/fetch_hx308_chemistry_repair_resources.py`. Checksums, URLs and license
notes are stored in
`reports/hx308-chemistry-repair-resources/resource_manifest.tsv`; external
payloads remain outside Git.

## Automatic repair gate

The first executable pass deliberately uses a narrow deterministic gate:

- exact source reaction alias or a unique Rhea master;
- exact mapping of every non-H+/non-H2O participant to one ModelSEED compound;
- exact core stoichiometric parity independent of orientation and scale;
- full database equation retained and independently mass/charge balanced;
- one intracellular compartment, with no inferred transport topology;
- no active compartment-aware chemistry duplicate;
- no generic, R-group or fractional compound;
- no name-only mapping.

H+ and H2O may be ignored only while selecting an exact core match. They remain
in the chosen database equation and in the final balance check.

## First-pass result

All 1,058 disabled reactions have exactly one row in
`chemistry_repair_decisions.tsv`. Five reactions were transactionally
standardized to balanced database chemistry: `DNK`, `GALK`, `SAT`, `UGLT` and
`UMPK`. `ACALD` resolves to chemistry already represented by active
`HXDRAFT_R00228_c`; it remains disabled as a redundant source record rather
than creating a duplicate reaction.

`ATDTM` remains unresolved because its Rhea-to-ModelSEED protonation crosswalk
is still imbalanced by one H and one charge. `SLI0300` and `SLI0301` remain
unresolved because `cys`/`oaser` lack an exact unique alias and `h2s` is
ambiguous. These records are not forced through the gate.

Only `GALK` (`A7093 and A7605`) and `UMPK` (`A3295 or A4362 or A4705 or A4989
or A7652`) have complete candidate GPRs after chemistry repair. Their bounds
remain zero because the source-model irreversible prior conflicts with the
ModelSEED reversible prior and Rhea supplies no direction for these mappings.
No incomplete-complex or Pfa/PKS-granularity candidate is automatically
promoted.

The repaired full GENRE retains all 4,046 reactions and all decisions. The
simulation-ready derivative contains 2,988 admitted reactions and excludes
the 1,058 still-disabled records. This separation preserves evidence without
making unaccepted candidates part of a formal simulation or MEMOTE target.

## Validation

- SBML/FBC round trip: PASS; zero libSBML errors and zero changed GPRs.
- Configured metabolic tasks: 10 PASS, 0 FAIL, 7 NOT_CONFIGURED.
- MEMOTE stoichiometric-consistency check: PASS after removing the unaccepted
  candidate layer from the simulation-ready artifact.
- Full MEMOTE 0.17.0 snapshot: 0.895874, 89 passed/118 failed/11 skipped;
  consistency section 0.953460. The run is bound to simulation-ready SBML
  SHA-256 `45b1161cea932e305316bd08378101e20ca7c3b6497cbfed172cdc247281e51b`
  under `reports/hx308-stage1-chemistry-repair/memote/`.

The remaining 1,052 unresolved records are the next repair queue, not deleted
evidence. Priority order is exact MNXref/Rhea/ChEBI reconciliation, the 142
two-reference clusters, explicit transport topology, discrete lipid-species
replacement, and manual direction/GPR adjudication.

An independent MNXref 4.5 pass subsequently emitted one exact-identifier audit
row for every disabled reaction. It found 25 exact undirected equation matches
(all marked balanced by MNXref), 66 exact reaction cross-references whose
equations disagree, 954 unresolved or ambiguous reaction cross-references,
eight unresolved or ambiguous compound cross-references, and five records
without an exact usable chemistry signature. MNXref direction support is
explicitly `false` for all rows and no bounds were changed. The 25 matches are
strong chemistry-review candidates, but identity agreement alone does not
satisfy GPR, compartment, direction, duplicate, energy-cycle or phenotype
gates. The full audit is stored in
`reports/hx308-stage1-chemistry-repair/mnxref_repair_candidates.tsv`.
