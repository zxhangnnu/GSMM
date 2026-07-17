#!/usr/bin/env python3
"""Freeze the external chemistry resources used to repair HX-308 reactions.

The default payload directory is ignored by Git.  Only the small TSV manifest is
intended to be versioned.  Downloads are written to ``.part`` files and resumed
with HTTP Range requests when the remote server supports them.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import tarfile
import tempfile
import urllib.error
import urllib.request
from datetime import date
from pathlib import Path
from typing import BinaryIO, Callable


RHEA_RELEASE = "141"
RHEA_RELEASE_DATE = "2026-06-10"
RHEA_BASE_URL = "https://ftp.expasy.org/databases/rhea"
RHEA_FILES = (
    "chebi_pH7_3_mapping.tsv",
    "rhea2xrefs.tsv",
    "rhea-obsoletes.tsv",
    "chebiId_name.tsv",
)

MNXREF_RELEASE = "4.5"
MNXREF_ARCHIVE_URL = "https://www.metanetx.org/ftp/4.5/mnxref_tsv.tar.gz"
MNXREF_FILES = (
    "chem_xref.tsv",
    "chem_prop.tsv",
    "reac_xref.tsv",
    "reac_prop.tsv",
)

RHEA_LICENSE = "CC BY 4.0"
RHEA_LICENSE_URL = "https://www.rhea-db.org/help/license-disclaimer"
MNXREF_LICENSE = (
    "CC BY 4.0 except where noted; upstream-source licensing restrictions "
    "remain applicable"
)
MNXREF_LICENSE_URL = "https://www.metanetx.org/mnxdoc/mnxref.html"
TRACKING_POLICY = "external payload excluded from Git; manifest only"
USER_AGENT = "HX308-GSMM-chemistry-repair/1.0"

UrlOpener = Callable[..., BinaryIO]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _content_range_start(value: str | None) -> int | None:
    if not value:
        return None
    match = re.fullmatch(r"bytes\s+(\d+)-\d+/(?:\d+|\*)", value.strip())
    return int(match.group(1)) if match else None


def _content_range_total(value: str | None) -> int | None:
    if not value:
        return None
    match = re.fullmatch(r"bytes\s+(?:\d+-\d+|\*)/(\d+)", value.strip())
    return int(match.group(1)) if match else None


def download(
    url: str,
    destination: Path,
    *,
    opener: UrlOpener = urllib.request.urlopen,
    timeout: int = 300,
) -> None:
    """Download *url* atomically, resuming an existing ``.part`` file."""

    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(destination.suffix + ".part")
    offset = partial.stat().st_size if partial.exists() else 0
    headers = {"User-Agent": USER_AGENT}
    if offset:
        headers["Range"] = f"bytes={offset}-"
    request = urllib.request.Request(url, headers=headers)

    try:
        response_context = opener(request, timeout=timeout)
    except urllib.error.HTTPError as error:
        if error.code == 416 and offset:
            total = _content_range_total(error.headers.get("Content-Range"))
            if total == offset:
                partial.replace(destination)
                return
        raise

    with response_context as response:
        status = getattr(response, "status", None)
        append = offset > 0 and status == 206
        if append:
            range_start = _content_range_start(response.headers.get("Content-Range"))
            if range_start != offset:
                raise OSError(
                    f"resume response for {url} started at {range_start}, expected {offset}"
                )
        content_length = int(response.headers.get("Content-Length", "0") or 0)
        expected_size = (offset if append else 0) + content_length if content_length else None
        with partial.open("ab" if append else "wb") as output:
            shutil.copyfileobj(response, output)

    if expected_size is not None and partial.stat().st_size != expected_size:
        raise OSError(
            f"incomplete download for {url}: expected {expected_size} bytes, "
            f"got {partial.stat().st_size}"
        )
    partial.replace(destination)


def fetch_text(
    url: str,
    *,
    opener: UrlOpener = urllib.request.urlopen,
    timeout: int = 300,
) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with opener(request, timeout=timeout) as response:
        return response.read().decode("utf-8")


def verify_rhea_release(
    base_url: str,
    *,
    opener: UrlOpener = urllib.request.urlopen,
) -> None:
    """Refuse a moving Rhea endpoint unless it still serves release 141."""

    properties_url = f"{base_url.rstrip('/')}/rhea-release.properties"
    properties: dict[str, str] = {}
    for line in fetch_text(properties_url, opener=opener).splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            properties[key.strip()] = value.strip()
    observed = properties.get("rhea.release.number")
    if observed != RHEA_RELEASE:
        raise RuntimeError(
            f"Rhea endpoint reports release {observed!r}, expected {RHEA_RELEASE}; "
            "do not label a newer moving snapshot as release 141"
        )


def extract_selected_mnxref_files(archive: Path, destination: Path) -> dict[str, Path]:
    """Extract exactly the four approved MNXref TSV members from *archive*."""

    destination.mkdir(parents=True, exist_ok=True)
    selected = set(MNXREF_FILES)
    with tempfile.TemporaryDirectory(prefix=".mnxref-extract-", dir=destination) as temp:
        staging = Path(temp)
        staged: dict[str, Path] = {}
        with tarfile.open(archive, mode="r:gz") as handle:
            for member in handle.getmembers():
                basename = Path(member.name).name
                if basename not in selected:
                    continue
                if basename in staged:
                    raise ValueError(f"duplicate MNXref archive member: {basename}")
                if not member.isfile():
                    raise ValueError(f"MNXref archive member is not a regular file: {member.name}")
                source = handle.extractfile(member)
                if source is None:
                    raise ValueError(f"could not read MNXref archive member: {member.name}")
                target = staging / basename
                with source, target.open("wb") as output:
                    shutil.copyfileobj(source, output)
                staged[basename] = target

        missing = selected.difference(staged)
        if missing:
            raise ValueError(f"MNXref archive is missing required members: {sorted(missing)}")

        installed: dict[str, Path] = {}
        for name in MNXREF_FILES:
            target = destination / name
            staged[name].replace(target)
            installed[name] = target
    return installed


MANIFEST_FIELDS = (
    "resource",
    "version_or_snapshot",
    "access_date",
    "source_url",
    "license_or_usage",
    "license_url",
    "local_path",
    "archive_member",
    "bytes",
    "sha256",
    "source_archive_sha256",
    "status",
    "tracking_policy",
)


def _row(
    *,
    resource: str,
    version: str,
    access_date: str,
    source_url: str,
    license_text: str,
    license_url: str,
    path: Path,
    archive_member: str = "",
    source_archive_sha256: str = "",
    status: str,
) -> dict[str, str | int]:
    return {
        "resource": resource,
        "version_or_snapshot": version,
        "access_date": access_date,
        "source_url": source_url,
        "license_or_usage": license_text,
        "license_url": license_url,
        "local_path": path.as_posix(),
        "archive_member": archive_member,
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
        "source_archive_sha256": source_archive_sha256,
        "status": status,
        "tracking_policy": TRACKING_POLICY,
    }


def write_manifest(path: Path, rows: list[dict[str, str | int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def freeze_resources(
    *,
    output_root: Path,
    manifest_path: Path,
    access_date: str,
    rhea_base_url: str = RHEA_BASE_URL,
    mnxref_archive_url: str = MNXREF_ARCHIVE_URL,
    opener: UrlOpener = urllib.request.urlopen,
) -> list[dict[str, str | int]]:
    """Download, validate, selectively extract, and manifest the repair inputs."""

    verify_rhea_release(rhea_base_url, opener=opener)
    rows: list[dict[str, str | int]] = []
    rhea_directory = output_root / "rhea" / RHEA_RELEASE
    for name in RHEA_FILES:
        url = f"{rhea_base_url.rstrip('/')}/tsv/{name}"
        path = rhea_directory / name
        if not path.exists():
            download(url, path, opener=opener)
        rows.append(
            _row(
                resource="Rhea",
                version=f"{RHEA_RELEASE} ({RHEA_RELEASE_DATE})",
                access_date=access_date,
                source_url=url,
                license_text=RHEA_LICENSE,
                license_url=RHEA_LICENSE_URL,
                path=path,
                status="downloaded_validated",
            )
        )
    # Detect a release rollover that happened while the four moving URLs were fetched.
    verify_rhea_release(rhea_base_url, opener=opener)

    mnxref_directory = output_root / "metanetx" / MNXREF_RELEASE
    archive = mnxref_directory / "mnxref_tsv.tar.gz"
    if not archive.exists():
        download(mnxref_archive_url, archive, opener=opener)
    archive_sha256 = sha256_file(archive)
    extracted = extract_selected_mnxref_files(archive, mnxref_directory)
    rows.append(
        _row(
            resource="MetaNetX/MNXref",
            version=MNXREF_RELEASE,
            access_date=access_date,
            source_url=mnxref_archive_url,
            license_text=MNXREF_LICENSE,
            license_url=MNXREF_LICENSE_URL,
            path=archive,
            source_archive_sha256=archive_sha256,
            status="downloaded_validated",
        )
    )
    for name in MNXREF_FILES:
        rows.append(
            _row(
                resource="MetaNetX/MNXref",
                version=MNXREF_RELEASE,
                access_date=access_date,
                source_url=mnxref_archive_url,
                license_text=MNXREF_LICENSE,
                license_url=MNXREF_LICENSE_URL,
                path=extracted[name],
                archive_member=name,
                source_archive_sha256=archive_sha256,
                status="extracted_validated",
            )
        )

    write_manifest(manifest_path, rows)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-root",
        type=Path,
        default=Path("data/external/hx308/chemistry-repair-resources"),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("reports/hx308-chemistry-repair-resources/resource_manifest.tsv"),
    )
    parser.add_argument("--access-date", default=date.today().isoformat())
    parser.add_argument("--rhea-base-url", default=RHEA_BASE_URL)
    parser.add_argument("--mnxref-archive-url", default=MNXREF_ARCHIVE_URL)
    args = parser.parse_args()

    rows = freeze_resources(
        output_root=args.output_root,
        manifest_path=args.manifest,
        access_date=args.access_date,
        rhea_base_url=args.rhea_base_url,
        mnxref_archive_url=args.mnxref_archive_url,
    )
    print(
        json.dumps(
            {
                "files": len(rows),
                "manifest": args.manifest.as_posix(),
                "payload_root": args.output_root.as_posix(),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
