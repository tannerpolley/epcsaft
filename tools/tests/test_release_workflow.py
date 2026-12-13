"""Exercise publication retries with a bare Git origin and a local release API stub."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from runpy import run_path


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


def test_private_qualification_inputs(tmp_path: Path) -> None:
    root = Path(__file__).resolve().parents[2]
    script = root / "data/tools/qualification_inputs.py"
    private = Path("data/packets/held-2014-strategy2/2/parameters/parameters.json")
    retained = Path("data/packets/figiel-2025-chloride-activity-refit/1/packet.toml")
    archive = subprocess.check_output(["git", "archive", "HEAD"], cwd=root)
    subprocess.run(["tar", "-x", "-C", tmp_path], input=archive, check=True)
    assert (tmp_path / retained).is_file() and not (tmp_path / private).exists()
    fixtures = tmp_path / "engine/tests/packets.py"
    assert run_path(str(fixtures))["PUBLIC_ARCHIVE"]
    native = Path("engine/tests/native/properties_temperature_law_checks.cpp")
    assert (tmp_path / native).read_bytes() != (root / native).read_bytes()
    cases = json.loads((tmp_path / "engine/tests/cases/competitor-cross-check/inputs/cases.json").read_bytes())
    assert set(cases["models"]) == {"C1", "C2", "C4", "C5"}
    assert len({q["id"] for q in cases["requests"]}) == 99
    check = [sys.executable, script, "check", tmp_path]
    subprocess.run(check, check=True)
    validate = [sys.executable, tmp_path / "data/tools/validate_packets.py"]
    subprocess.run(validate, check=True, stdout=subprocess.DEVNULL)
    # A renamed copy evades both export-ignore and packet manifest checks.
    copy = tmp_path / "unlisted.json"
    copy.write_bytes((root / private).read_bytes())
    refusal = subprocess.run(check, check=False, capture_output=True, text=True)
    assert refusal.returncode and "unlisted.json" in refusal.stderr
    copy.unlink()
    # A single copied source line is smaller than the private file and defeats whole-file checks.
    law = root / "engine/tests/native/fixtures/held-2014.inc"
    model = json.loads((root / "engine/tests/cases/competitor-cross-check/inputs/held-2014.json").read_bytes())
    for name, line in (
        ("law.cpp", next(row for row in law.read_text().splitlines() if "water-na/" in row)),
        ("parameters.py", f'("component/chloride-anion/segment_diameter", active, {model["components"][2]["sigma"]})'),
    ):
        copy = tmp_path / "engine/tests" / name
        copy.write_text(line)
        refusal = subprocess.run(check, check=False, capture_output=True, text=True)
        assert refusal.returncode and name in refusal.stderr
        copy.unlink()
    subprocess.run([sys.executable, script, "restore", tmp_path], check=True)
    assert (tmp_path / private).read_bytes() == (root / private).read_bytes()
    assert (tmp_path / native).read_bytes() == (root / native).read_bytes()
    assert not run_path(str(fixtures))["PUBLIC_ARCHIVE"]
    subprocess.run(validate, check=True, stdout=subprocess.DEVNULL)
    refusal = subprocess.run(check, check=False, capture_output=True, text=True)
    assert refusal.returncode and "held-2014-strategy2" in refusal.stderr
    # Losing only the older version leaves the current component index unchanged.
    (tmp_path / "data/packets/held-2014-strategy2/1").rename(tmp_path / "missing-version")
    refusal = subprocess.run(validate, check=False, capture_output=True, text=True)
    assert refusal.returncode and "Missing locked packet held-2014-strategy2/1" in refusal.stdout
