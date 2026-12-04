import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
BRANCH = "t3/finished-task"
REF = f"refs/heads/{BRANCH}"


class PruneWorktreesTest(unittest.TestCase):
    def setUp(self):
        temp = self.enterContext(tempfile.TemporaryDirectory())
        root = Path(temp)
        self.main = root / "main"
        self.remote = root / "origin.git"
        self.worktree = root / "task"
        self.env = dict(
            os.environ, GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1"
        )
        self.main.mkdir()
        self.git("init", "--quiet", "--initial-branch=main")
        self.git("config", "user.name", "Worktree Test")
        self.git("config", "user.email", "test@example.com")
        (self.main / "base").write_text("base\n")
        self.git("add", "base")
        self.git("commit", "--quiet", "-m", "Base")
        self.git("worktree", "add", "--quiet", "-b", BRANCH, self.worktree)
        (self.worktree / "change").write_text("change\n")
        self.git("add", "change", cwd=self.worktree)
        self.git("commit", "--quiet", "-m", "Topic commit", cwd=self.worktree)
        self.head = self.git("rev-parse", REF)
        self.git("merge", "--quiet", "--squash", BRANCH)
        self.git("commit", "--quiet", "-m", "Squashed topic")
        self.git("clone", "--quiet", "--bare", self.main, self.remote)
        self.git("remote", "add", "origin", self.remote)
        self.git("fetch", "--quiet", "origin")

        self.tools = self.main / "tools"
        self.tools.mkdir()
        for name in ("prune-worktrees", "archive-worktree", "host_state.py"):
            shutil.copy(TOOLS / name, self.tools)
        bin_dir = root / "bin"
        bin_dir.mkdir()
        self.env["TEST_GIT"] = shutil.which("git")
        self.env["PATH"] = os.pathsep.join((str(bin_dir), self.env["PATH"]))
        self.pull_file = root / "pulls.json"
        self.env["TEST_PULLS"] = str(self.pull_file)
        (bin_dir / "git").write_text(f"""#!/bin/sh
if [ "$*" = 'remote get-url origin' ]; then
    echo https://github.com/owner/repo.git
else
    if [ "$1" = push ] && [ -n "$TEST_REMOTE_TIP" ]; then
        "$TEST_GIT" -C "$TEST_REMOTE" update-ref "{REF}" "$TEST_REMOTE_TIP" "{self.head}" || exit
    fi
    if [ "$3" = status ] && [ "$2" = "$TEST_ADVANCE_BEFORE_REMOVE" ]; then
        if [ -f "$2/../first-status" ]; then
            "$TEST_GIT" -C "$2" commit --quiet --allow-empty -m "Concurrent follow-up" || exit
        else
            touch "$2/../first-status"
        fi
    fi
    exec "$TEST_GIT" "$@"
fi
""")
        (bin_dir / "gh").write_text("""#!/usr/bin/env python3
import json
import os
import re
import subprocess
import sys
from urllib.parse import parse_qs

with open(os.environ["TEST_PULLS"]) as fixture:
    pulls = json.load(fixture)
if sys.argv[2] == "graphql":
    assert {"owner=owner", "repo=repo"} <= set(sys.argv)
    assert any(arg.startswith("branch=") for arg in sys.argv)
    query = next(arg for arg in sys.argv if arg.startswith("query="))
    assert "states: MERGED" in query and "headRefName: $branch" in query
    base = re.search(r'baseRefName: *"([^"]+)"', query)
    nodes = [
        {"headRefName": pr["head"]["ref"], "headRefOid": pr["head"]["sha"]}
        for pr in pulls.get("closed", [])
        if pr["merged_at"] and (base is None or pr["baseRefName"] == base[1])
    ]
    if change := os.environ.get("TEST_GIT_DURING_LOOKUP"):
        subprocess.run([os.environ["TEST_GIT"], *json.loads(change)], check=True)
    page_size = int(re.search(r'first: *([0-9]+)', query)[1])
    cursor = None
    while True:
        start = int(cursor) if cursor else 0
        end = start + page_size
        for node in nodes[start:end]:
            print(json.dumps(node))
        if end >= len(nodes) or "--paginate" not in sys.argv:
            break
        if not all(field in query for field in ("pageInfo", "hasNextPage", "endCursor")):
            break
        assert "$endCursor: String" in query and "after: $endCursor" in query
        cursor = str(end)
else:
    endpoint, query = sys.argv[2].split("?")
    assert endpoint == "repos/owner/repo/pulls"
    params = parse_qs(query)
    assert params["state"] == ["open"]
    print(json.dumps(pulls.get("open", []) if params["page"] == ["1"] else []))
""")
        for name in ("git", "gh"):
            (bin_dir / name).chmod(0o755)
        self.pull_file.write_text(json.dumps({"closed": [self.pull()]}))

    def git(self, *args, cwd=None):
        return subprocess.check_output(
            ["git", *args], cwd=cwd or self.main, env=self.env, text=True
        ).strip()

    def pull(self, *, merged=True, branch=BRANCH, base="main", sha=None):
        return {
            "merged_at": "2026-12-03T22:23:54Z" if merged else None,
            "baseRefName": base,
            "head": {"ref": branch, "sha": sha or self.head},
        }

    def prune(self, *args, exit_code=0):
        result = subprocess.run(
            [sys.executable, self.tools / "prune-worktrees", *args],
            cwd=self.main,
            env=self.env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, exit_code, result.stderr)
        return result.stdout

    def advance(self, *, remote=False):
        self.git(
            "commit",
            "--quiet",
            "--allow-empty",
            "-m",
            "Unmerged follow-up",
            cwd=self.worktree,
        )
        tip = self.git("rev-parse", REF)
        if remote:
            self.git("push", "--quiet", "origin", BRANCH)
            self.git("reset", "--hard", self.head, cwd=self.worktree)
        return tip

    def assert_tips(self, local, remote):
        self.assertEqual(self.git("for-each-ref", "--format=%(objectname)", REF), local)
        self.assertEqual(
            self.git("for-each-ref", "--format=%(objectname)", REF, cwd=self.remote),
            remote,
        )

    def test_squash_merged_t3_branch_and_remote_are_pruned(self):
        self.assertIn("removed", self.prune(self.worktree))
        self.assertFalse(self.worktree.exists())
        self.assert_tips("", "")

    def test_squash_merged_worktree_with_deleted_remote_is_pruned(self):
        self.git("update-ref", "-d", REF, self.head, cwd=self.remote)
        self.assertIn("removed", self.prune(self.worktree))
        self.assertFalse(self.worktree.exists())
        self.assert_tips("", "")

    def test_no_paths_leaves_linked_worktree_intact(self):
        self.prune()
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(self.head, self.head)

    def test_ancestor_is_pruned_without_a_pr(self):
        self.pull_file.write_text("{}")
        tip = self.git("rev-parse", "origin/main")
        self.git("reset", "--hard", tip, cwd=self.worktree)
        self.git("update-ref", REF, tip, self.head, cwd=self.remote)
        self.assertIn("removed", self.prune(self.worktree))
        self.assertFalse(self.worktree.exists())
        self.assert_tips("", "")

    def test_tag_named_origin_main_does_not_qualify_unmerged_work(self):
        self.pull_file.write_text("{}")
        self.git("tag", "origin/main", self.head)
        self.assertIn("(unmerged)", self.prune(self.worktree))
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(self.head, self.head)

    def test_unmerged_local_follow_up_is_kept(self):
        tip = self.advance()
        self.assertIn("(unmerged)", self.prune(self.worktree))
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(tip, self.head)

    def test_head_advanced_during_merge_lookup_is_kept(self):
        self.env["TEST_GIT_DURING_LOOKUP"] = json.dumps(
            ["-C", str(self.worktree), "commit", "--quiet", "--allow-empty", "-m", "Concurrent follow-up"]
        )
        self.prune(self.worktree)
        self.assertTrue(self.worktree.is_dir())
        tip = self.git("rev-parse", "HEAD", cwd=self.worktree)
        self.assertNotEqual(tip, self.head)
        self.assert_tips(tip, self.head)

    def test_head_detached_during_merge_lookup_is_kept(self):
        self.env["TEST_GIT_DURING_LOOKUP"] = json.dumps(
            ["-C", str(self.worktree), "switch", "--quiet", "--detach"]
        )
        self.prune(self.worktree)
        self.assertTrue(self.worktree.is_dir())
        self.assertIn("detached", self.git("worktree", "list", "--porcelain"))
        self.assert_tips(self.head, self.head)

    def test_head_advanced_during_final_status_check_is_kept(self):
        self.env["TEST_ADVANCE_BEFORE_REMOVE"] = str(self.worktree)
        self.prune(self.worktree)
        self.assertTrue(self.worktree.is_dir())
        tip = self.git("rev-parse", "HEAD", cwd=self.worktree)
        self.assertNotEqual(tip, self.head)
        self.assert_tips(tip, self.head)

    def test_unmerged_remote_follow_up_is_kept(self):
        tip = self.advance(remote=True)
        self.assertIn(f"kept remote {BRANCH}", self.prune(self.worktree))
        self.assertFalse(self.worktree.exists())
        self.assert_tips("", tip)

    def test_remote_updated_after_inspection_is_kept(self):
        tip = self.advance()
        self.git("push", "--quiet", "origin", f"{tip}:refs/heads/concurrent-writer")
        self.git("reset", "--hard", self.head, cwd=self.worktree)
        self.env.update(TEST_REMOTE=str(self.remote), TEST_REMOTE_TIP=tip)
        self.prune(self.worktree, exit_code=1)
        self.assertFalse(self.worktree.exists())
        self.assert_tips(self.head, tip)

    def test_open_pr_blocks_cleanup_even_with_a_merged_pr(self):
        self.pull_file.write_text(
            json.dumps({"closed": [self.pull()], "open": [self.pull(merged=False)]})
        )
        self.assertIn("(open PR)", self.prune(self.worktree))
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(self.head, self.head)

    def test_closed_unmerged_pr_and_wrong_branch_do_not_qualify(self):
        self.pull_file.write_text(
            json.dumps({"closed": [self.pull(merged=False), self.pull(branch="other")]})
        )
        self.assertIn("(unmerged)", self.prune(self.worktree))
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(self.head, self.head)

    def test_pr_merged_into_another_base_does_not_qualify(self):
        self.pull_file.write_text(json.dumps({"closed": [self.pull(base="develop")]}))
        self.assertIn("(unmerged)", self.prune(self.worktree))
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(self.head, self.head)

    def test_pr_on_second_graphql_page_qualifies(self):
        older_head = self.git("rev-parse", f"{self.head}^")
        self.pull_file.write_text(
            json.dumps({"closed": [self.pull(sha=older_head)] * 100 + [self.pull()]})
        )
        self.assertIn("removed", self.prune(self.worktree))
        self.assertFalse(self.worktree.exists())
        self.assert_tips("", "")

    def test_dry_run_leaves_worktree_refs_and_kept_file_intact(self):
        listing = self.main.parent / "kept.md"
        listing.write_text("prior results\n")
        output = self.prune("--dry-run", "--kept-file", listing, self.worktree)
        self.assertIn("would archive and remove", output)
        self.assertIn(f"would delete branch {BRANCH} and its merged remote", output)
        self.assertTrue(self.worktree.is_dir())
        self.assert_tips(self.head, self.head)
        self.assertEqual(listing.read_text(), "prior results\n")


if __name__ == "__main__":
    unittest.main()
