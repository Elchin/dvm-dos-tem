set -e
P=~/tem-dev/panarctic_ready; W=$P/wt; cd $W
test "$(git rev-parse --short=8 HEAD)" = 1b755f08; test -z "$(git status --porcelain)"
FW=external/Fireweed; test -z "$(git -C $FW status --porcelain)"
mkdir -p scripts/external_patches/Fireweed $P/logs $P/time
# make the one-line edit in the clone, capture it as a patch, then restore the clone to pristine a3391c0
sed -i 's/\[\](int i) { return i == 0.0; }/[](double w) { return w == 0.0; }/' $FW/C++/FireweedRAFireSpread.cpp
git -C $FW diff --stat | grep -q "1 insertion"
{ echo "Fireweed a3391c0 (45fbc5c): the all-zero fuel-loading check took w_o_ij as int, so every loading"
  echo "below 1 kg m-2 counted as zero and SpreadCalcsRothermelAlbini_Het returned R = I_R = 0 (tundra fuel"
  echo "beds never ignite under fire_process_wildfire). Take the loadings as double. Applied by scripts/get_external.sh."
  echo "Upstream: JoshuaRady/Fireweed (not reported/pushed from here)."
  echo
  git -C $FW diff; } > scripts/external_patches/Fireweed/0001-all-zero-fuel-check-double.patch
git -C $FW checkout -q -- C++/FireweedRAFireSpread.cpp; test -z "$(git -C $FW status --porcelain)"
cat > scripts/get_external.sh <<'EOF'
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
EOF
bash scripts/get_external.sh; bash scripts/get_external.sh
git -C $FW diff | tail -4; sed -n 2119p $FW/C++/FireweedRAFireSpread.cpp
# fresh-fetch test: copy only scripts/ into an empty scratch tree and fetch from GitHub
F=$P/processfire_fetchtest; test ! -e $F; mkdir -p $F; cp -a scripts/get_external.sh $F/; mkdir -p $F/scripts; mv $F/get_external.sh $F/scripts/; cp -a scripts/external_patches $F/scripts/
bash $F/scripts/get_external.sh > $P/logs/pf_fetchtest.log 2>&1; cat $P/logs/pf_fetchtest.log
diff -r -q -x .git $F/external/Fireweed $FW && echo FRESH_FETCH_MATCHES_WT
diff -r -q -x .git $F/external/Burnup external/Burnup && echo BURNUP_MATCHES
git status --short
( J=2 /usr/bin/time -f "build_pf %e s wall %U user %S sys" -o $P/time/build_pf.time bash ~/tem-dev/build.sh $W > $P/logs/build_pf.log 2>&1; echo "rc=$?" >> $P/logs/build_pf.log )
grep -c "FireweedRAFireSpread" $P/logs/build_pf.log; grep -E "^\S*(g\+\+|x86_64|.*-c ).*\.cpp" -o $P/logs/build_pf.log | grep -o "[A-Za-z_]*\.cpp" | sort | uniq -c | head; tail -1 $P/logs/build_pf.log
test ! -e $P/bins/binFW; cp -a dvmdostem $P/bins/binFW; md5sum $P/bins/binFW $P/bins/binHD; cat $P/time/build_pf.time
echo S1DONE
