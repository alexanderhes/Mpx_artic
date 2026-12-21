#!/usr/bin/env bash
# Install clair3 models into assets/artic_models/.
#
# artic >= 1.10.0 runs Clair3 2.x, which uses pytorch models (pileup.pt,
# full_alignment.pt). Earlier artic used TensorFlow checkpoints (pileup.index,
# pileup.data-00000-of-00001, ...). The two are NOT interchangeable: a
# TensorFlow model in a Clair3 2.x container fails at variant calling.
#
#   scripts/get_clair3_models.sh --list
#   scripts/get_clair3_models.sh --all
#   scripts/get_clair3_models.sh r1041_e82_400bps_sup_v520
#
# Model names and URLs are read from artic.utils.CLAIR3_MANIFEST inside the
# container the pipeline actually uses, so this cannot drift from it.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$ROOT/assets/artic_models"
IMAGE="${ARTIC_IMAGE:-quay.io/biocontainers/artic:1.12.1--pyhdfd78af_0}"

usage() {
    cat >&2 <<USAGE
usage: $(basename "$0") [--all | --list | <model-name> ...]

  --list   show the manifest, and which models are installed in which format
  --all    install every model in the manifest
  <name>   install just these models

Destination: $DEST
Manifest read from: $IMAGE  (override with ARTIC_IMAGE)
USAGE
    exit 2
}

[[ $# -eq 0 ]] && usage

MANIFEST="$(docker run --rm "$IMAGE" python -c "
from artic.utils import CLAIR3_MANIFEST
for m in CLAIR3_MANIFEST:
    print(m['name'], m['model_url'], m.get('pytorch', False))
")"

installed_format() {
    if [[ -f "$DEST/$1/pileup.pt" ]]; then echo pytorch
    elif [[ -f "$DEST/$1/pileup.index" ]]; then echo "tensorflow(STALE)"
    else echo "-"
    fi
}

if [[ "$1" == "--list" ]]; then
    printf '%-34s %-11s %s\n' MODEL WANTS INSTALLED
    while read -r name url pytorch; do
        printf '%-34s %-11s %s\n' "$name" \
            "$([[ $pytorch == True ]] && echo pytorch || echo tensorflow)" \
            "$(installed_format "$name")"
    done <<< "$MANIFEST"
    exit 0
fi

if [[ "$1" == "--all" ]]; then
    WANTED=$(awk '{print $1}' <<< "$MANIFEST")
else
    WANTED="$*"
fi

for name in $WANTED; do
    read -r _ url pytorch <<< "$(awk -v n="$name" '$1==n' <<< "$MANIFEST")"
    if [[ -z "${url:-}" ]]; then
        echo "ERROR: '$name' is not in the manifest of $IMAGE" >&2
        exit 1
    fi
    if [[ "$pytorch" != "True" ]]; then
        echo "ERROR: '$name' is not a pytorch model in this manifest; this script only installs pytorch models." >&2
        exit 1
    fi

    tmp="$(mktemp -d)"
    for f in pileup.pt full_alignment.pt; do
        if ! curl -fsSL -o "$tmp/$f" "${url%/}/$f"; then
            echo "ERROR: failed to download $name/$f from ${url%/}/$f" >&2
            rm -rf "$tmp"
            exit 1
        fi
    done

    mkdir -p "$DEST/$name"
    # Remove any TensorFlow checkpoint left over from an older artic, so a
    # stale model cannot be picked up by mistake.
    rm -f "$DEST/$name"/pileup.index "$DEST/$name"/pileup.data-* \
          "$DEST/$name"/full_alignment.index "$DEST/$name"/full_alignment.data-*
    mv "$tmp"/pileup.pt "$tmp"/full_alignment.pt "$DEST/$name/"
    rm -rf "$tmp"

    printf '%-34s installed, %s\n' "$name" "$(du -sh "$DEST/$name" | cut -f1)"
done
