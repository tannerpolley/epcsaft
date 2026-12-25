#!/usr/bin/env bash
# Restore omitted FeOs packets from hash-pinned molecular and group sources.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
files=()
if [[ ! -f data/packets/feos-esper-2023/1/packet.toml || ! -f data/packets/feos-rehner-2023/1/packet.toml ]]; then
    files+=(gross2001 gross2002 esper2023 rehner2023_binary)
fi
for packet in data/packets/feos-{sauer2014,rehner2023}-{homo,hetero}; do
    if [[ ! -f "$packet/1/packet.toml" ]]; then
        files+=(sauer2014_{homo,hetero} rehner2023_{homo,hetero}{,_binary})
        break
    fi
done
if (( ${#files[@]} == 0 )); then
    exit 0
fi
commit=$(sed -n 's/^REPO, COMMIT, TREE = "[^"]*", "\([0-9a-f]*\)".*/\1/p' data/tools/import_feos.py)
: "${commit:?no pinned FeOs commit in data/tools/import_feos.py}"
downloads=$(mktemp -d)
trap 'rm -rf "$downloads"' EXIT
for name in "${files[@]}"; do
    curl --retry 3 -fsSL -o "$downloads/$name.json" \
        "https://raw.githubusercontent.com/feos-org/feos/$commit/parameters/pcsaft/$name.json"
done
python3 data/tools/import_feos.py "$downloads"
