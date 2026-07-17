import hashlib
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
COMMIT_MSG_HOOK = REPOSITORY_ROOT / ".githooks" / "commit-msg"
PRE_COMMIT_HOOK = REPOSITORY_ROOT / ".githooks" / "pre-commit"
ROUTINE_VALIDATOR = (
    REPOSITORY_ROOT / "scripts" / "git" / "validate-routine-change.sh"
)


class CommitReviewPolicyTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.repository = Path(self.temporary_directory.name)
        self.run_command("git", "init", "-q")
        self.run_command("git", "config", "user.name", "Fixture Author")
        self.run_command("git", "config", "user.email", "fixture@example.invalid")

        validator = self.repository / "scripts" / "git" / ROUTINE_VALIDATOR.name
        validator.parent.mkdir(parents=True)
        shutil.copy2(ROUTINE_VALIDATOR, validator)

        (self.repository / "README.md").write_text("baseline\n")
        self.run_command("git", "add", "README.md")
        self.run_command("git", "commit", "-q", "--no-verify", "-m", "initial fixture")

    def tearDown(self):
        self.temporary_directory.cleanup()

    def run_command(self, *command, check=True):
        return subprocess.run(
            command,
            cwd=self.repository,
            text=True,
            capture_output=True,
            check=check,
        )

    def run_hook(self, paragraphs):
        message_file = self.repository / ".git" / "COMMIT_EDITMSG"
        message_file.write_text("\n\n".join(paragraphs) + "\n")
        return self.run_command(
            "bash", str(COMMIT_MSG_HOOK), str(message_file), check=False
        )

    def stage_path(self, path, content):
        target = self.repository / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content)
        self.run_command("git", "add", "--", path)

    def test_routine_documentation_change_passes(self):
        self.stage_path("README.md", "corrected wording\n")
        result = self.run_hook(
            (
                "docs(notes): correct fixture wording",
                "Changes: Correct a documentation-only fixture.",
                "Method: Change one Markdown line.",
                "Validation: Run the commit-message hook fixture.",
                "Review-Scope: routine",
                "Review-Reason: The change is documentation-only and non-substantive.",
            )
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Routine change scope PASS", result.stdout)

    def test_routine_executable_change_fails(self):
        self.stage_path("src/gsmm/behavior.py", "VALUE = 1\n")
        result = self.run_hook(
            (
                "fix(core): alter fixture behavior",
                "Changes: Alter executable behavior.",
                "Method: Add a Python module.",
                "Validation: Run the commit-message hook fixture.",
                "Review-Scope: routine",
                "Review-Reason: Incorrectly classified fixture.",
            )
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires Review-Scope: major", result.stderr)

    def test_routine_scientific_documentation_change_fails(self):
        self.stage_path("docs/research/conclusion.md", "changed conclusion\n")
        result = self.run_hook(
            (
                "docs(research): alter fixture conclusion",
                "Changes: Alter a scientific conclusion.",
                "Method: Add a research document.",
                "Validation: Run the commit-message hook fixture.",
                "Review-Scope: routine",
                "Review-Reason: Incorrectly classified fixture.",
            )
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires Review-Scope: major", result.stderr)

    def test_major_change_with_exact_bindings_passes(self):
        self.stage_path("src/gsmm/behavior.py", "VALUE = 1\n")
        subject = "fix(core): alter reviewed fixture behavior"
        changes = "Alter executable behavior in the fixture."
        method = "Add a staged Python module."
        validation = "Run the commit-message hook fixture."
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
        result = self.run_hook(
            (
                subject,
                f"Changes: {changes}",
                f"Method: {method}",
                f"Validation: {validation}",
                "Review-Scope: major",
                "Review-Agent: /test/independent-reviewer",
                "Review-Verdict: PASS",
                f"Reviewed-Tree: {tree}",
                f"Reviewed-Message: {reviewed_message}",
            )
        )
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_major_change_with_stale_tree_fails(self):
        self.stage_path("src/gsmm/behavior.py", "VALUE = 1\n")
        result = self.run_hook(
            (
                "fix(core): alter stale fixture behavior",
                "Changes: Alter executable behavior in the fixture.",
                "Method: Add a staged Python module.",
                "Validation: Run the commit-message hook fixture.",
                "Review-Scope: major",
                "Review-Agent: /test/independent-reviewer",
                "Review-Verdict: PASS",
                f"Reviewed-Tree: {'0' * 40}",
                f"Reviewed-Message: {'0' * 64}",
            )
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Staged tree changed after subagent review", result.stderr)

    def test_pre_commit_has_no_repository_specific_file_size_cap(self):
        text = PRE_COMMIT_HOOK.read_text(encoding="utf-8")
        self.assertNotIn("max_bytes", text)
        self.assertNotIn("larger than 10 MiB", text)


if __name__ == "__main__":
    unittest.main()
