#!/bin/bash
# Fetch the external Reburn modules at the pinned hashes (merge plan section 2.1; Reburn discussion #789). 2026-12-08: bumped for rady/WIEMIP4 (Msg is a pointer in Fireweed a3391c0; was 31051b0 / 6d56e29).
# Usage: scripts/get_external.sh   (from the repo root). HPC nodes without GitHub: run on a login node or unpack a vendored tarball.
set -e
cd "$(dirname "$0")/.."
FW_HASH=a3391c0; BU_HASH=cd48660
for spec in "Fireweed $FW_HASH" "Burnup $BU_HASH"; do
  set -- $spec
  if [ ! -d external/$1/.git ]; then git clone -q https://github.com/JoshuaRady/$1.git external/$1; fi
  git -C external/$1 fetch -q origin
  git -C external/$1 checkout -q $2
  echo "external/$1 at $(git -C external/$1 rev-parse --short HEAD)"
done
