#!/usr/bin/env bash
set -euo pipefail
tag="v$VERSION"
api="repos/$GITHUB_REPOSITORY/releases/$RELEASE_ID"
gh api "$api" | jq -e --arg t "$tag" --arg sha "$GITHUB_SHA" '.draft and .tag_name==$t and .target_commitish==$sha'
gh api --paginate "$api/assets" | jq -r '.[] | (.digest|ltrimstr("sha256:"))+"  "+.name' | sort > assets.txt
echo "$DIGEST  assets.txt" | sha256sum -c -
ref="refs/tags/$tag"
remote=$(git ls-remote --refs origin "$ref")
if [[ -z "$remote" ]]; then
  git -c user.name=github-actions -c user.email=github-actions@users.noreply.github.com tag -a "$tag" "$GITHUB_SHA" -m "ePC-SAFT $VERSION"
  git push origin "$ref"
else
  git fetch --no-tags origin "$ref"
  test "$(git rev-parse 'FETCH_HEAD^{commit}')" = "$GITHUB_SHA"
fi
gh api -X PATCH "$api" -F draft=false --jq .html_url
