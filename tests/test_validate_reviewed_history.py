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

    def reviewed_commit(self, subject):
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
        message = "\n\n".join(
            (
                subject,
                f"Changes: {changes}",
                f"Method: {method}",
                f"Validation: {validation}",
                "Review-Agent: /test/independent-reviewer",
                "Review-Verdict: PASS",
                f"Reviewed-Tree: {tree}",
                f"Reviewed-Message: {reviewed_message}",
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
