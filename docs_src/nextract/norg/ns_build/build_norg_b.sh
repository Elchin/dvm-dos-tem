#!/bin/bash
# NORG builds (section 42), -j2. Pre-NORG copies first (copies, nothing moved or deleted).
cd ~/tem-dev/nextract
for t in wt prod_wt; do
  if [ ! -e $t/obj_pre42 ] && false; then cp -a $t/obj $t/obj_pre42; cp -a $t/dvmdostem $t/obj_pre42/dvmdostem_pre42; fi
done
for t in wt prod_wt; do
  echo "$t start $(date -u +%T)"
  J=2 bash ~/tem-dev/build.sh ~/tem-dev/nextract/$t > build42b_$t.log 2>&1; echo "$t model rc=$? $(date -u +%T)"
  J=2 bash ~/tem-dev/build.sh ~/tem-dev/nextract/$t unittest DOCTEST_ARGS="-tc=NORG*,NSTARVE*,NX*" > ut42b_$t.log 2>&1; echo "$t unit rc=$? $(date -u +%T)"; tail -4 ut42_$t.log
done
echo BUILDDONE
