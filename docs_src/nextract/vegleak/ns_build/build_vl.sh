#!/bin/bash
# VEGLEAK builds (section 43), -j2: model + filtered unit tests, both trees.
cd ~/tem-dev/nextract
for t in prod_wt wt; do
  J=2 bash ~/tem-dev/build.sh ~/tem-dev/nextract/$t > build43_$t.log 2>&1; echo "$t model rc=$?"
  J=2 bash ~/tem-dev/build.sh ~/tem-dev/nextract/$t unittest DOCTEST_ARGS="-tc=VEGLEAK*,NORG*,NSTARVE*,NX*" > ut43_$t.log 2>&1; echo "$t unit rc=$?"; tail -4 ut43_$t.log
done
