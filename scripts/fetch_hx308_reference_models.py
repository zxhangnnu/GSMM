#!/usr/bin/env python3
"""Fetch currently accessible official thraustochytrid reference-model files."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import urllib.request
import zipfile
from pathlib import Path


ICY_SOURCE_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4609125/supplementaryFiles"
ICY_ARCHIVE_SHA256 = "be83a0be09bf9e3fa0653d6692e73e6d2527bd875b4c31978178ebbb50c3cc58"
ICY_MEMBER = "12864_2015_2042_MOESM1_ESM.xml"
ICY_MODEL_SHA256 = "0d88cd5399c8e9c82c105bcfed3b66a892e21a16d2e15d3ab31065fbe60d1491"
BIORXIV_BASE = (
    "https://www.biorxiv.org/content/biorxiv/early/2020/11/08/"
    "2020.11.06.371070"
)
BIORXIV_FILES = (
    ("DC1/embed/media-1.xlsx?download=true", "SuppInfo_Biomass_Composition.xlsx",
     "7e0e13cf6b3b878281c2c927a9fe9ad9ada5b15e8f25f0357d61b20e01368d32", None, None),
    ("DC5/embed/media-5.xlsx?download=true", "SuppInfo_Gene_reannotation.xlsx",
     "70b7112a6610ffcebca3ade4ae4ec4572eeda6c82b659d43a9be9260b9d2c6ad", None, None),
    ("DC10/embed/media-10.zip?download=true", "draftModel.zip",
     "997a9fe26bbfb2a3f3fa723dbeaf343b8e6edd85c3ea3901ae1780db140d9d55",
     "SuppInfo_draftModel.xml", "iVS1191_draft.xml"),
    ("DC11/embed/media-11.zip?download=true", "iCS1079.zip",
     "4355e57e80d3b875aa93ea2d6b2e1a7e03267700f88166f7d82270248e0f3506",
     "SuppInfo_iCS1079.xml", "iCS1079.xml"),
    ("DC12/embed/media-12.zip?download=true", "iCY1170_DHA.zip",
     "93b2653c9c45cb41487a8eabfa1bfe0a67c49fbaf79ae52c82bb0180c6248b77",
     "SuppInfo_iCY1170_DHA.xml", "iCY1170_DHA_biorxiv_L3.xml"),
    ("DC13/embed/media-13.zip?download=true", "iVS1191.zip",
     "1d9abe02a40da5c9c0b4cd3655f71f70885b8ba84214d75671db7590ff83653b",
     "SuppInfo_iVS1191.xml", "iVS1191.xml"),
    ("DC14/embed/media-14.zip?download=true", "keggModel.zip",
     "3c5386202a49fcb1a5d165217d615784a0f0656468428e9fb7c8582af13bff5a",
     "SuppInfo_keggModel.xml", "iVS1191_kegg_draft.xml"),
)
BIORXIV_MODEL_HASHES = {
    "iVS1191_draft.xml": "ab1c3202d69031d0b65c0b70073b382c423078d79ea1221c8e962919b964ff09",
    "iCS1079.xml": "c1106ebb65991945e4a9c52221f1e0b170edd5e91fec8cbf539a323f4572c8d5",
    "iCY1170_DHA_biorxiv_L3.xml": "9da54045714e3153a4b8d7e6a070584a47d64211e112875a98c480deaa467be1",
    "iVS1191.xml": "7dc70852cbdf9d2bf80ed214986c956e6e3cddb2ffd0f9e497b80ce28f9eb1be",
    "iVS1191_kegg_draft.xml": "dd40a2aceac2b4c8789cb9f82d13185fd658d191ef3091ea0cfcaf0fff463b09",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_hash(path: Path, expected: str) -> None:
    observed = sha256_file(path)
    if observed != expected:
        raise ValueError(f"SHA-256 mismatch for {path}: expected {expected}, observed {observed}")


def download_verified(url: str, path: Path, expected: str) -> None:
    if path.exists() and sha256_file(path) == expected:
        return
    request = urllib.request.Request(url, headers={"User-Agent": "HX308-GSMM/1.0"})
    partial = path.with_suffix(path.suffix + ".part")
    with urllib.request.urlopen(request, timeout=300) as response, partial.open("wb") as output:
        shutil.copyfileobj(response, output, length=1024 * 1024)
    partial.replace(path)
    require_hash(path, expected)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-root",
        type=Path,
        default=Path("data/external/hx308/reference_models"),
    )
    args = parser.parse_args()
    source_dir = args.output_root / "sources" / "icy1170_dha"
    model_dir = args.output_root / "models"
    source_dir.mkdir(parents=True, exist_ok=True)
    model_dir.mkdir(parents=True, exist_ok=True)
    archive = source_dir / "PMC4609125_supplementary.zip"
    download_verified(ICY_SOURCE_URL, archive, ICY_ARCHIVE_SHA256)
    with zipfile.ZipFile(archive) as bundle:
        member = next(name for name in bundle.namelist() if name.endswith(ICY_MEMBER))
        with bundle.open(member) as source, (model_dir / "iCY1170_DHA.xml").open("wb") as output:
            shutil.copyfileobj(source, output)
    require_hash(model_dir / "iCY1170_DHA.xml", ICY_MODEL_SHA256)
    print(f"verified: {model_dir / 'iCY1170_DHA.xml'}")

    biorxiv_dir = args.output_root / "sources" / "ivs1191_biorxiv_2020-11-08"
    biorxiv_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for suffix, filename, expected_hash, member, model_filename in BIORXIV_FILES:
        url = f"{BIORXIV_BASE}/{suffix}"
        source_path = biorxiv_dir / filename
        download_verified(url, source_path, expected_hash)
        record = {
            "url": url,
            "path": source_path.as_posix(),
            "bytes": source_path.stat().st_size,
            "sha256": expected_hash,
        }
        if member and model_filename:
            with zipfile.ZipFile(source_path) as bundle:
                with bundle.open(member) as source, (model_dir / model_filename).open("wb") as output:
                    shutil.copyfileobj(source, output)
            require_hash(model_dir / model_filename, BIORXIV_MODEL_HASHES[model_filename])
            record["extracted_model"] = (model_dir / model_filename).as_posix()
            record["extracted_sha256"] = BIORXIV_MODEL_HASHES[model_filename]
            print(f"verified: {model_dir / model_filename}")
        records.append(record)
    manifest = {
        "source": "bioRxiv official supplementary material",
        "preprint_doi": "10.1101/2020.11.06.371070",
        "accessed": "2026-07-16",
        "license": "CC BY-NC-ND 4.0 as stated by the preprint",
        "files": records,
    }
    (biorxiv_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
