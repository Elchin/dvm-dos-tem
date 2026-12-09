#!/bin/bash
# Fetch the external Reburn modules at the pinned hashes (merge plan section 2.1; Reburn discussion #789). 2026-12-08: bumped for rady/WIEMIP4 (Msg is a pointer in Fireweed a3391c0; was 31051b0 / 6d56e29).
# 2026-12-08: local fixes in scripts/external_patches/<Module>/*.patch are applied after the checkout (idempotent;
#   taken back out before a pin change). Fireweed 0001: all-zero fuel check took loadings as int (process fire never ignites).
# Usage: scripts/get_external.sh   (from the repo root). HPC nodes without GitHub: run on a login node or unpack a vendored tarball.
set -e
cd "$(dirname "$0")/.."
FW_HASH=a3391c0; BU_HASH=cd48660; PD="$PWD/scripts/external_patches"
for spec in "Fireweed $FW_HASH" "Burnup $BU_HASH"; do
  set -- $spec; M=$1; H=$2; R=external/$M
  if [ ! -d $R/.git ]; then git clone -q https://github.com/JoshuaRady/$M.git $R; fi
  if [ "$(git -C $R rev-parse HEAD)" != "$(git -C $R rev-parse -q --verify "$H^{commit}" || true)" ]; then
    for p in $(ls -r "$PD/$M"/*.patch 2>/dev/null); do   # take our patches out so the checkout is clean
      if git -C $R apply -R --check "$p" 2>/dev/null; then git -C $R apply -R "$p"; fi
    done
    git -C $R fetch -q origin
    git -C $R checkout -q $H
  fi
  for p in "$PD/$M"/*.patch; do
    [ -e "$p" ] || continue
    if git -C $R apply -R --check "$p" 2>/dev/null; then echo "  $M: $(basename $p) already applied"
    else git -C $R apply "$p"; echo "  $M: applied $(basename $p)"; fi
  done
  echo "external/$M at $(git -C $R rev-parse --short HEAD)$(git -C $R diff --quiet || echo ' + local patches')"
done
