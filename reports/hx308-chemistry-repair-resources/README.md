# Chemistry-repair resource snapshot

`resource_manifest.tsv` records the exact Rhea 141 synchronized-ChEBI and
MNXref 4.5 files frozen on 2026-07-17, including source URLs, versions, license
notes, byte sizes and SHA-256 checksums. The 1.7 GB external payload is retained
under `data/external/hx308/chemistry-repair-resources/` and excluded from Git;
only this manifest and documentation are versioned.

Rebuild with:

```bash
.venv/modeling/bin/python scripts/fetch_hx308_chemistry_repair_resources.py \
  --access-date 2026-07-17
```
