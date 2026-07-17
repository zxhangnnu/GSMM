import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
VALIDATOR = REPOSITORY_ROOT / "scripts/git/validate-reviewed-history.sh"


class ReviewedHistoryValidatorTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.repository = Path(self.temporary_directory.name)
        self.run_command("git", "init", "-q")
        self.run_command("git", "config", "user.name", "Review Test")
        self.run_command("git", "config", "user.email", "review@example.invalid")
        self.run_command("git", "config", "core.hooksPath", "/dev/null")
        (self.repository / "baseline.txt").write_text("baseline\n")
        self.run_command("git", "add", "baseline.txt")
        self.run_command("git", "commit", "-q", "-m", "baseline")
        self.base = self.run_command("git", "rev-parse", "HEAD").stdout.strip()

    def tearDown(self):
        self.temporary_directory.cleanup()

    def run_command(self, *command, check=True, input_text=None):
        environment = os.environ.copy()
        environment.update(
            {
                "GIT_AUTHOR_DATE": "2026-07-17T00:00:00+00:00",
                "GIT_COMMITTER_DATE": "2026-07-17T00:00:00+00:00",
            }
        )
        return subprocess.run(
            command,
            cwd=self.repository,
            env=environment,
            input=input_text,
            text=True,
            capture_output=True,
            check=check,
        )

    def reviewed_commit(self, subject, explicit_scope=False):
        changes = "Record the validator regression-test fixture."
        method = "Create a deterministic temporary Git commit."
        validation = "The fixture is evaluated by the reviewed-history validator."
        self.run_command("git", "add", "-A")
        tree = self.run_command("git", "write-tree").stdout.strip()
        description = "\n".join(
            (
                subject,
                f"Changes: {changes}",
                f"Method: {method}",
                f"Validation: {validation}",
                "",
            )
        )
        reviewed_message = hashlib.sha256(description.encode()).hexdigest()
        paragraphs = [
            subject,
            f"Changes: {changes}",
            f"Method: {method}",
            f"Validation: {validation}",
        ]
        if explicit_scope:
            paragraphs.append("Review-Scope: major")
        paragraphs.extend(
            (
                "Review-Agent: /test/independent-reviewer",
                "Review-Verdict: PASS",
                f"Reviewed-Tree: {tree}",
                f"Reviewed-Message: {reviewed_message}",
            )
        )
        message = "\n\n".join(paragraphs)
        self.run_command("git", "commit", "-q", "-F", "-", input_text=message)

    def routine_commit(self, subject, reason="Documentation-only correction."):
        changes = "Record the routine-scope regression-test fixture."
        method = "Create a deterministic documentation-only commit."
        validation = "The fixture is evaluated by the review-scope validator."
        self.run_command("git", "add", "-A")
        message = "\n\n".join(
            (
                subject,
                f"Changes: {changes}",
                f"Method: {method}",
                f"Validation: {validation}",
                "Review-Scope: routine",
                f"Review-Reason: {reason}",
            )
        )
        self.run_command("git", "commit", "-q", "-F", "-", input_text=message)

    def validate(self):
        return self.run_command(
            "bash", str(VALIDATOR), self.base, "HEAD", check=False
        )

    def delete_and_commit(self, path):
        path.unlink()
        self.reviewed_commit("test(history): remove transient fixture")

    def test_safe_reviewed_commit_passes(self):
        (self.repository / "safe.txt").write_text("safe\n")
        self.reviewed_commit("test(history): add safe fixture")
        result = self.validate()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_safe_explicit_major_commit_passes(self):
        (self.repository / "safe.txt").write_text("safe\n")
        self.reviewed_commit("test(history): add explicit major fixture", True)
        result = self.validate()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_safe_routine_documentation_commit_passes(self):
        path = self.repository / "README.md"
        path.write_text("corrected wording\n")
        self.routine_commit("docs(readme): correct routine fixture")
        result = self.validate()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_routine_executable_path_fails(self):
        path = self.repository / "src" / "gsmm" / "behavior.py"
        path.parent.mkdir(parents=True)
        path.write_text("VALUE = 1\n")
        self.routine_commit("fix(core): misclassify executable fixture")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires Review-Scope: major", result.stderr)

    def test_routine_missing_reason_fails(self):
        path = self.repository / "README.md"
        path.write_text("corrected wording\n")
        self.run_command("git", "add", "-A")
        message = "\n\n".join(
            (
                "docs(notes): omit routine reason",
                "Changes: Record a malformed routine fixture.",
                "Method: Create a deterministic documentation commit.",
                "Validation: The history validator checks the fixture.",
                "Review-Scope: routine",
            )
        )
        self.run_command("git", "commit", "-q", "-F", "-", input_text=message)
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("missing 'Review-Reason", result.stderr)

    def test_routine_size_limit_fails(self):
        path = self.repository / "README.md"
        path.write_text("line\n" * 121)
        self.routine_commit("docs(readme): exceed routine size")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("limit is 120", result.stderr)

    def test_post_policy_commit_missing_scope_fails(self):
        marker = self.repository / "scripts" / "git" / "validate-routine-change.sh"
        marker.parent.mkdir(parents=True)
        marker.write_text("#!/usr/bin/env bash\n")
        self.reviewed_commit("chore(governance): omit active policy scope")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("after the review-scope policy became active", result.stderr)

    def test_deleted_policy_marker_does_not_restore_legacy_mode(self):
        marker = self.repository / "scripts" / "git" / "validate-routine-change.sh"
        marker.parent.mkdir(parents=True)
        marker.write_text("#!/usr/bin/env bash\n")
        self.reviewed_commit("chore(governance): activate scope fixture", True)
        marker.unlink()
        (self.repository / "after-policy.txt").write_text("missing scope\n")
        self.reviewed_commit("test(history): omit scope after marker deletion")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("after the review-scope policy became active", result.stderr)

    def test_routine_scientific_document_path_fails(self):
        path = self.repository / "docs" / "data" / "scientific.md"
        path.parent.mkdir(parents=True)
        path.write_text("scientific interpretation\n")
        self.routine_commit("docs(data): misclassify scientific fixture")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires Review-Scope: major", result.stderr)

    def test_routine_qa_report_path_fails(self):
        path = self.repository / "reports" / "hx308-stage1-qa" / "README.md"
        path.parent.mkdir(parents=True)
        path.write_text("QA status changed\n")
        self.routine_commit("docs(qa): misclassify QA fixture")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires Review-Scope: major", result.stderr)

    def test_routine_symbolic_link_fails(self):
        path = self.repository / "README.md"
        path.symlink_to("baseline.txt")
        self.routine_commit("docs(readme): add symbolic-link fixture")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mode 100644", result.stderr)

    def test_routine_lfs_pointer_fails(self):
        path = self.repository / "README.md"
        path.write_text(
            "version https://git-lfs.github.com/spec/v1\n"
            f"oid sha256:{'0' * 64}\n"
            "size 123\n"
        )
        self.routine_commit("docs(readme): add LFS-pointer fixture")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Git LFS pointer", result.stderr)

    def test_transient_sensitive_path_fails(self):
        path = self.repository / ".env"
        path.write_text("TOKEN=fixture-not-a-secret\n")
        self.reviewed_commit("test(history): add sensitive fixture")
        self.delete_and_commit(path)
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("likely credential path", result.stderr)

    def test_transient_large_blob_fails(self):
        path = self.repository / "large.bin"
        path.write_bytes(b"x" * (10 * 1024 * 1024 + 1))
        self.reviewed_commit("test(history): add oversized fixture")
        self.delete_and_commit(path)
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("larger than 10 MiB", result.stderr)

    def test_transient_invalid_lfs_pointer_fails(self):
        attributes = self.repository / ".gitattributes"
        payload = self.repository / "payload.bin"
        attributes.write_text("*.bin filter=lfs diff=lfs merge=lfs -text\n")
        payload.write_text("not an LFS pointer\n")
        self.reviewed_commit("test(history): add invalid lfs fixture")
        payload.unlink()
        attributes.unlink()
        self.reviewed_commit("test(history): remove transient fixtures")
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("does not store a valid pointer", result.stderr)

    def test_transient_whitespace_error_fails(self):
        path = self.repository / "whitespace.txt"
        path.write_text("trailing whitespace   \n")
        self.reviewed_commit("test(history): add whitespace fixture")
        self.delete_and_commit(path)
        result = self.validate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("trailing whitespace", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
