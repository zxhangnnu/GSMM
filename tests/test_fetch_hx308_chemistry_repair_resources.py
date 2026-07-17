from __future__ import annotations

import csv
import hashlib
import importlib.util
import io
import sys
import tarfile
import tempfile
from pathlib import Path

import pytest


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "scripts/fetch_hx308_chemistry_repair_resources.py"
)
SPEC = importlib.util.spec_from_file_location("fetch_hx308_chemistry_repair_resources", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class FakeResponse(io.BytesIO):
    def __init__(self, payload: bytes, *, status: int, headers: dict[str, str]) -> None:
        super().__init__(payload)
        self.status = status
        self.headers = headers

    def __enter__(self) -> "FakeResponse":
        return self

    def __exit__(self, *args: object) -> None:
        self.close()


def add_tar_member(handle: tarfile.TarFile, name: str, payload: bytes) -> None:
    member = tarfile.TarInfo(name)
    member.size = len(payload)
    handle.addfile(member, io.BytesIO(payload))


def create_mnxref_fixture(path: Path, *, omit: str | None = None) -> dict[str, bytes]:
    payloads = {
        name: f"#{name}\nfixture\n".encode("utf-8") for name in MODULE.MNXREF_FILES
    }
    with tarfile.open(path, mode="w:gz") as handle:
        for name, payload in payloads.items():
            if name != omit:
                add_tar_member(handle, f"mnxref/{name}", payload)
        add_tar_member(handle, "mnxref/ignored.tsv", b"not requested\n")
    return payloads


def test_download_resumes_partial_file_with_range_request() -> None:
    with tempfile.TemporaryDirectory() as directory:
        destination = Path(directory) / "resource.tsv"
        partial = destination.with_suffix(".tsv.part")
        partial.write_bytes(b"abc")

        def opener(request: object, *, timeout: int) -> FakeResponse:
            assert timeout == 300
            assert request.get_header("Range") == "bytes=3-"
            return FakeResponse(
                b"def",
                status=206,
                headers={"Content-Length": "3", "Content-Range": "bytes 3-5/6"},
            )

        MODULE.download("https://example.invalid/resource.tsv", destination, opener=opener)
        assert destination.read_bytes() == b"abcdef"
        assert not partial.exists()


def test_download_restarts_when_server_ignores_range_request() -> None:
    with tempfile.TemporaryDirectory() as directory:
        destination = Path(directory) / "resource.tsv"
        partial = destination.with_suffix(".tsv.part")
        partial.write_bytes(b"stale-prefix")

        def opener(request: object, *, timeout: int) -> FakeResponse:
            assert timeout == 300
            assert request.get_header("Range") == "bytes=12-"
            return FakeResponse(
                b"complete",
                status=200,
                headers={"Content-Length": "8"},
            )

        MODULE.download("https://example.invalid/resource.tsv", destination, opener=opener)
        assert destination.read_bytes() == b"complete"


def test_extracts_only_approved_mnxref_members() -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        archive = root / "fixture.tar.gz"
        payloads = create_mnxref_fixture(archive)
        output = root / "output"

        extracted = MODULE.extract_selected_mnxref_files(archive, output)

        assert set(extracted) == set(MODULE.MNXREF_FILES)
        assert {path.name for path in output.iterdir()} == set(MODULE.MNXREF_FILES)
        for name, payload in payloads.items():
            assert extracted[name].read_bytes() == payload


def test_missing_mnxref_member_fails_before_installing_payloads() -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        archive = root / "fixture.tar.gz"
        create_mnxref_fixture(archive, omit="reac_prop.tsv")
        output = root / "output"

        with pytest.raises(ValueError, match="reac_prop.tsv"):
            MODULE.extract_selected_mnxref_files(archive, output)

        assert list(output.iterdir()) == []


def test_freeze_resources_uses_local_fixtures_and_writes_auditable_manifest() -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        rhea = root / "rhea-source"
        (rhea / "tsv").mkdir(parents=True)
        (rhea / "rhea-release.properties").write_text(
            "rhea.release.number=141\nrhea.release.date=2026-06-10\n",
            encoding="utf-8",
        )
        for name in MODULE.RHEA_FILES:
            (rhea / "tsv" / name).write_text(f"#{name}\nfixture\n", encoding="utf-8")

        archive = root / "mnxref_tsv.tar.gz"
        create_mnxref_fixture(archive)
        output = root / "payload"
        manifest = root / "reports" / "resource_manifest.tsv"

        rows = MODULE.freeze_resources(
            output_root=output,
            manifest_path=manifest,
            access_date="2026-07-17",
            rhea_base_url=rhea.as_uri(),
            mnxref_archive_url=archive.as_uri(),
        )

        assert len(rows) == 9
        assert not (output / "metanetx/4.5/ignored.tsv").exists()
        with manifest.open(encoding="utf-8", newline="") as handle:
            manifest_rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(manifest_rows) == 9
        assert {row["resource"] for row in manifest_rows} == {
            "Rhea",
            "MetaNetX/MNXref",
        }
        assert {row["access_date"] for row in manifest_rows} == {"2026-07-17"}
        assert {row["tracking_policy"] for row in manifest_rows} == {
            MODULE.TRACKING_POLICY
        }
        for row in manifest_rows:
            path = Path(row["local_path"])
            assert path.is_file()
            assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
            assert row["license_or_usage"]
            assert row["license_url"].startswith("https://")
        extracted_rows = [row for row in manifest_rows if row["archive_member"]]
        assert {row["archive_member"] for row in extracted_rows} == set(
            MODULE.MNXREF_FILES
        )
        assert len({row["source_archive_sha256"] for row in extracted_rows}) == 1


def test_rhea_release_mismatch_is_rejected() -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "rhea-release.properties").write_text(
            "rhea.release.number=142\n", encoding="utf-8"
        )
        with pytest.raises(RuntimeError, match="expected 141"):
            MODULE.verify_rhea_release(root.as_uri())
