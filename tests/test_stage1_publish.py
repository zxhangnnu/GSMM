from __future__ import annotations

import hashlib
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


class Stage1PublishTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.directory = ROOT / "models/hx308/stage1"
        cls.manifest = json.loads((cls.directory / "manifest.json").read_text(encoding="utf-8"))

    def test_bundle_is_explicitly_a_draft(self) -> None:
        self.assertEqual(
            self.manifest["status"],
            "comprehensive_stage1_draft_not_release_accepted",
        )

    def test_artifact_hashes_match(self) -> None:
        for artifact in self.manifest["artifacts"].values():
            path = self.directory / artifact["path"]
            self.assertTrue(path.is_file(), path)
            self.assertEqual(path.stat().st_size, artifact["bytes"])
            self.assertEqual(sha256(path), artifact["sha256"])

    def test_primary_model_counts_and_memote_hash_match(self) -> None:
        from cobra.io import read_sbml_model

        primary = self.directory / self.manifest["primary_artifact"]
        model = read_sbml_model(str(primary))
        counts = self.manifest["counts"]
        self.assertEqual(len(model.reactions), counts["reactions"])
        self.assertEqual(len(model.metabolites), counts["metabolites"])
        self.assertEqual(len(model.genes), counts["genes"])
        self.assertEqual(self.manifest["memote"]["model_sha256"], sha256(primary))
        self.assertEqual(self.manifest["sbml_roundtrip"]["status"], "PASS")

    def test_manifest_declares_two_content_states_and_verifies_aliases(self) -> None:
        from cobra.io import read_sbml_model
        from scripts.publish_hx308_stage1 import model_content_fingerprint

        relationship = self.manifest["artifact_relationship"]
        self.assertEqual(relationship["artifact_files"], 3)
        self.assertEqual(relationship["sbml_content_states"], 2)
        simulation = read_sbml_model(str(self.directory / "iHX308-GEM-v0.1.xml"))
        full = read_sbml_model(str(self.directory / "iHX308-GENRE-v0.1-full-reconstruction.xml"))
        self.assertEqual(model_content_fingerprint(simulation), model_content_fingerprint(full))
        self.assertEqual(
            model_content_fingerprint(simulation),
            relationship["comprehensive_content_fingerprint_sha256"],
        )
        counts = self.manifest["counts"]
        self.assertEqual(sum(reaction.bounds != (0.0, 0.0) for reaction in simulation.reactions), counts["nonzero_default_bound_reactions"])
        self.assertEqual(sum(reaction.bounds == (0.0, 0.0) for reaction in simulation.reactions), counts["zero_bound_reactions"])

    def test_large_comprehensive_sbml_artifacts_are_not_size_limited(self) -> None:
        attributes = (ROOT / ".gitattributes").read_text(encoding="utf-8")
        readme = (self.directory / "README.md").read_text(encoding="utf-8")
        for name in ("iHX308-GEM-v0.1.xml", "iHX308-GENRE-v0.1-full-reconstruction.xml"):
            self.assertNotIn(
                f"models/hx308/stage1/{name} filter=lfs diff=lfs merge=lfs -text",
                attributes,
            )
        self.assertIn("stored as complete files", readme)
        self.assertIn("does not impose a 10 MiB", readme)


if __name__ == "__main__":
    unittest.main()
