#!/usr/bin/env bash
# Run on the matching Linux runner. The container sees only the source archive
# and empty output directories, never the checkout's caches or compiled files.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
version=$1 platform=$2 commit=$3 archive=$(realpath "$4")
[[ $version =~ ^3\.1[234]$ ]] || { echo "Unsupported Python: $version" >&2; exit 2; }
case "$platform" in
    # quay.io/pypa, 2026.12.11-1
    manylinux_2_28_x86_64) digest=a68affc83eb85ea2d53c3ae9a72166148da53633b0a0e78b09b4ada08d958f5e ;;
    manylinux_2_28_aarch64) digest=daedec8eee37001857cff8e048a301ccb6b70ac8e3c7200b6c431a8748028e96 ;;
    *) echo "Unsupported platform: $platform" >&2; exit 2 ;;
esac
[[ $platform == "manylinux_2_28_$(uname -m)" ]] || { echo "Wrong runner architecture" >&2; exit 2; }
[[ $commit =~ ^[0-9a-f]{40}$ && $commit == "$(git rev-parse HEAD)" ]] || { echo "Wrong candidate commit" >&2; exit 2; }
prefix=epcsaft-$(<engine/VERSION.txt)
[[ ${archive##*/} == "$prefix.tar.gz" ]] || { echo "Wrong candidate filename" >&2; exit 2; }
# Match the release git archive, including the PAX revision, before executing it.
git archive --prefix="$prefix/" "$commit" | cmp - <(gzip -dc "$archive")
for dir in dist wheel-sources wheel-evidence; do
    mkdir -p "$dir"
    [[ -z $(ls -A "$dir") ]] || { echo "Expected empty $dir" >&2; exit 2; }
done
image="quay.io/pypa/$platform@sha256:$digest"
docker run --rm -v "$archive:/candidate/$prefix.tar.gz:ro" \
    -v "$PWD/dist:/dist" -v "$PWD/wheel-sources:/wheel-sources" -v "$PWD/wheel-evidence:/wheel-evidence" \
    -e SOURCE_DATE_EPOCH="$(git show -s --format=%ct "$commit")" \
    "$image" bash -euo pipefail -c '
        mkdir /src && cd /src
        tar -xzf /candidate/*.tar.gz --strip-components=1
        exec bash tools/manylinux-build.sh "$@"
    ' bash "$version" "$platform" "$commit" "$image" 2>&1 | tee wheel-evidence/build.log
wheels=(dist/*.whl)
abi=cp${version//./}
[[ ${#wheels[@]} == 1 && ${wheels[0]} == dist/"$prefix-$abi-$abi-"*"$platform"*.whl ]]
sha256sum "$archive" "${wheels[0]}" wheel-sources/* >wheel-evidence/SHA256SUMS
bash tools/check-wheel-container.sh "${wheels[0]}" "$image" "$archive"
