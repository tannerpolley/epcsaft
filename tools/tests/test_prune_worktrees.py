"""Test the evidence wrapper at the shared-pruner JSON boundary."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
BRANCH = "issue-452"
REF = f"refs/heads/{BRANCH}"


class PruneWorktreesTest(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.main, self.remote, self.task = (root / name for name in ("main", "origin.git", "task"))
        self.main.mkdir()
        self.env = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1"}
        self.git("init", "-q", "-b", "main")
        self.git("config", "user.name", "Prune Test")
        self.git("config", "user.email", "test@example.com")
        (self.main / ".gitignore").write_text("build/\n", encoding="utf-8")
        self.git("add", ".gitignore")
        self.git("commit", "-qm", "Base")
        self.git("worktree", "add", "-qb", BRANCH, self.task)
        self.git("-C", self.task, "commit", "-qm", "Task", "--allow-empty")
        self.head = self.git("rev-parse", REF)
        self.git("clone", "-q", "--bare", self.main, self.remote)
        self.git("remote", "add", "origin", self.remote)
        self.git("fetch", "-q", "origin")
        self.tools = self.main / "tools"
        self.tools.mkdir()
        for name in ("prune-worktrees", "archive-worktree", "host_state.py"):
            shutil.copy(TOOLS / name, self.tools)
        binary = root / "bin"
        binary.mkdir()
        self.plan = root / "plan.json"
        self.entry = {
            "kind": "worktree", "path": str(self.task), "branch": BRANCH, "head": self.head,
            "action": "remove", "reason": "pr-head-sha #17", "proof": "pr-head-sha #17", "remote": True,
        }
        self.env.update(PATH=f"{binary}{os.pathsep}{self.env['PATH']}", TEST_GIT=shutil.which("git"),
                        TEST_PLAN=str(self.plan))
        for name, script in {
            "git": '''if [ "$*" = "remote get-url origin" ]; then
    echo https://github.com/owner/repo
else
    exec "$TEST_GIT" "$@"
fi
''',
            "gh": '''case "$2" in
    */issues/452) echo '{"state":"closed"}' ;;
    *page=2) echo '[]' ;;
    *page=1) echo "${TEST_OPEN_PULLS:-[]}" ;;
    *) exit 2 ;;
esac
''',
            "prune-merged-worktrees": '''[ "$1" = --repo ] && [ "$3 $4 $5" = "--no-fetch --dry-run --json" ] || exit 2
cat "$TEST_PLAN"
''',
        }.items():
            executable = binary / name
            executable.write_text("#!/bin/sh\n" + script, encoding="utf-8")
            executable.chmod(0o755)

    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.main, env=self.env, text=True).strip()

    def prune(self, *args, entries=None):
        report = [{"error": None, "warnings": [], "entries": [self.entry] if entries is None else entries}]
        self.plan.write_text(json.dumps(report), encoding="utf-8")
        result = subprocess.run(
            [sys.executable, self.tools / "prune-worktrees", *args],
            cwd=self.main, env=self.env, capture_output=True, text=True, check=True,
        )
        return result.stdout

    def test_merge_proof_archives_ignored_evidence_before_removal(self):
        evidence = self.task / "build/evidence.txt"
        evidence.parent.mkdir()
        evidence.write_text("a numerical result\n", encoding="utf-8")
        other = self.task.parent / "other"
        self.git("worktree", "add", "-qb", "other-task", other)
        self.assertIn("removed", self.prune(self.task))
        self.assertFalse(self.task.exists())
        self.assertTrue(other.exists())
        archive, = (self.main / "build/archive").glob("*.tar.zst")
        restored = subprocess.check_output(["tar", "--zstd", "-xOf", archive, "build/evidence.txt"], text=True)
        self.assertEqual(restored, "a numerical result\n")
        self.assertFalse(self.git("for-each-ref", REF))
        self.assertFalse(self.git("ls-remote", "origin", REF))

    def test_no_paths_leaves_worktree_and_branch_intact(self):
        self.prune()
        self.assertTrue(self.task.is_dir())
        self.assertEqual(self.git("rev-parse", REF), self.head)

    def test_dirty_archive_refusal_keeps_worktree_and_branch(self):
        (self.task / "unsaved").write_text("work in progress", encoding="utf-8")
        kept = self.task.parent / "kept"
        self.assertIn("archive-worktree failed", self.prune("--kept-file", kept, self.task))
        self.assertIn(str(self.task), kept.read_text(encoding="utf-8"))
        self.assertEqual(self.git("rev-parse", REF), self.head)

    def test_head_moved_since_shared_preview_is_kept(self):
        self.git("-C", self.task, "commit", "-qm", "follow-up", "--allow-empty")
        self.assertIn("archive-worktree failed", self.prune(self.task))
        self.assertTrue(self.task.is_dir())
        self.assertNotEqual(self.git("rev-parse", REF), self.head)

    def test_open_pr_blocks_even_a_proven_merge(self):
        self.env["TEST_OPEN_PULLS"] = json.dumps([{"head": {"ref": BRANCH}}])
        self.assertIn("open PR", self.prune(self.task))
        self.assertTrue(self.task.is_dir())

    def test_unmerged_closed_issue_only_archived_by_request(self):
        self.entry.update(action="keep", reason="unmerged (1 ahead)", proof=None, remote=False)
        self.assertIn("unmerged", self.prune(self.task))
        self.assertIn("removed", self.prune("--archive-unmerged", self.task))
        tag = f"refs/tags/archive/{BRANCH}"
        self.assertEqual(self.git("rev-parse", tag), self.head)
        self.assertIn(self.head, self.git("ls-remote", "origin", tag))
        self.assertIn(self.head, self.git("ls-remote", "origin", REF))

    def test_dry_run_leaves_worktree_refs_and_kept_file_intact(self):
        kept = self.task.parent / "kept"
        kept.write_text("prior results\n", encoding="utf-8")
        self.assertIn("would archive and remove", self.prune("--dry-run", "--kept-file", kept, self.task))
        self.assertTrue(self.task.is_dir())
        self.assertEqual(self.git("rev-parse", REF), self.head)
        self.assertEqual(kept.read_text(encoding="utf-8"), "prior results\n")

    def test_unknown_issue_keeps_branch_and_still_deletes_merged_branches(self):
        self.git("branch", "t3code/583521e1", self.head)
        self.git("branch", "merged-later", "main")
        main_head = self.git("rev-parse", "main")
        entries = [
            self.entry,
            {"kind": "branch", "path": None, "branch": "t3code/583521e1", "head": self.head,
             "action": "keep", "reason": "unmerged (1 ahead)", "proof": None, "remote": False},
            {"kind": "branch", "path": None, "branch": "merged-later", "head": main_head,
             "action": "remove", "reason": "ancestor", "proof": "ancestor", "remote": False},
        ]
        output = self.prune("--archive-unmerged", entries=entries)
        self.assertIn("issue 583521 state unknown", output)
        self.assertIn("deleted branch merged-later", output)
        self.assertEqual(self.git("rev-parse", "refs/heads/t3code/583521e1"), self.head)
        self.assertFalse(self.git("for-each-ref", "refs/heads/merged-later"))

    def test_nested_baseline_and_outer_worktree_are_both_removed(self):
        nested = self.task / "build/base"
        self.git("worktree", "add", "-q", "--detach", nested, "main")
        main_head = self.git("rev-parse", "main")
        entries = [
            self.entry,
            {"kind": "worktree", "path": str(nested), "branch": None, "head": main_head,
             "action": "keep", "reason": f"part of worktree {self.task}", "proof": "ancestor", "remote": False},
        ]
        output = self.prune(nested, self.task, entries=entries)
        self.assertNotIn("kept ", output)
        self.assertFalse(nested.exists())
        self.assertFalse(self.task.exists())
        self.assertFalse(self.git("for-each-ref", REF))


if __name__ == "__main__":
    unittest.main()
