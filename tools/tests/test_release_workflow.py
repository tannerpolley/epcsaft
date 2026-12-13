"""Exercise publication retries with a bare Git origin and a local release API stub."""

import hashlib
import os
import subprocess
from pathlib import Path


def test_retry_after_tag_push(tmp_path: Path) -> None:
    def git(*args: str) -> str:
        return subprocess.check_output(["git", *args], cwd=tmp_path, text=True).strip()

    git("init", "--bare", "-q", "origin.git")
    git("init", "-q")
    git("config", "user.name", "tester")
    git("config", "user.email", "tester@example.test")
    git("remote", "add", "origin", str(tmp_path / "origin.git"))
    git("commit", "-q", "--allow-empty", "-m", "candidate")
    commit = git("rev-parse", "HEAD")
    ref = "refs/tags/v0.2.2"

    gh = tmp_path / "gh"
    gh.write_text("""#!/bin/bash
set -eu
case "$*" in
  "api repos/owner/repo/releases/1")
    jq -n --arg sha "$GITHUB_SHA" --argjson draft "$DRAFT" \
      '{draft:$draft, tag_name:"v0.2.2", target_commitish:$sha}' ;;
  "api --paginate repos/owner/repo/releases/1/assets")
    jq -n '[range(0;30) | {name:("asset-"+tostring),digest:"sha256:first"}]'
    jq -n '[{name:"last",digest:("sha256:"+env.LAST)}]' ;;
  "api -X PATCH repos/owner/repo/releases/1 -F draft=false --jq .html_url")
    echo patch >> calls
    exit "$PATCH_STATUS" ;;
  *) exit 42 ;;
esac
""")
    gh.chmod(0o755)
    script = Path(__file__).resolve().parents[1] / "publish-release.sh"

    listing = sorted([f"first  asset-{i}\n" for i in range(30)] + ["second  last\n"])

    def publish(draft: bool = True, patch_status: int = 0, last: str = "second") -> int:
        env = dict(
            os.environ,
            PATH=f"{tmp_path}:{os.environ['PATH']}",
            GITHUB_SHA=commit,
            GITHUB_REPOSITORY="owner/repo",
            VERSION="0.2.2",
            RELEASE_ID="1",
            DIGEST=hashlib.sha256("".join(listing).encode()).hexdigest(),
            LAST=last,
            DRAFT=str(draft).lower(),
            PATCH_STATUS=str(patch_status),
        )
        return subprocess.run(["bash", script], cwd=tmp_path, env=env, check=False).returncode

    assert publish(last="changed") != 0
    assert not git("ls-remote", "--refs", "origin", ref)
    assert publish(patch_status=22) == 22
    remote_tag = git("ls-remote", "--refs", "origin", ref)
    assert remote_tag and git("cat-file", "-t", ref) == "tag"
    assert publish() == 0
    assert git("ls-remote", "--refs", "origin", ref) == remote_tag

    assert publish(draft=False) != 0
    git("commit", "-q", "--allow-empty", "-m", "different commit")
    commit = git("rev-parse", "HEAD")
    assert publish() != 0
    assert (tmp_path / "calls").read_text().splitlines() == ["patch", "patch"]
