#!/bin/bash
# NSTARVE builds, -j2
cd ~/tem-dev/nextract
for t in wt prod_wt; do
  echo "$t start $(date -u +%T)"
  J=2 bash ~/tem-dev/build.sh ~/tem-dev/nextract/$t > build40_$t.log 2>&1; echo "$t model rc=$? $(date -u +%T)"
  J=2 bash ~/tem-dev/build.sh ~/tem-dev/nextract/$t unittest > ut40_$t.log 2>&1; echo "$t unit rc=$? $(date -u +%T)"; tail -4 ut40_$t.log
done
echo BUILDDONE
