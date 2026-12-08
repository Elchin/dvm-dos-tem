#!/bin/bash
# S116 commit on feat/n-ri-candidate (local; hooks on; no push). Books the commit wall.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; WT=$N/wt; W=$WT/docs_src/nextract/regs116; cd $WT
[ "$(git rev-parse --abbrev-ref HEAD)" = feat/n-ri-candidate ] || exit 1
mkdir -p $W/data/time docs_src/nextract/regs103/_aside; cp -n $T/out/N2_T_R116_*.time $W/data/time/
cp -n $T/regr116/ident_*.txt $W/data/ 2>/dev/null; cp -n $T/src/init/go116a.log $T/src/init/go116b2.log $T/src/init/go116c.log $T/src/init/build116b.log $T/src/init/build116.log $W/data/ 2>/dev/null
cp -n $T/sites2/N2_T_R116_T5_K/r116_record.json $W/data/r116_T5_K_record.json
git mv docs_src/nextract/regs103/PLAN_B2a_staged_s103.md docs_src/nextract/regs103/_aside/PLAN_B2a_staged_s103.md || exit 1
git add src/Cohort.cpp src/Integrator.cpp src/ModelData.cpp src/Soil_Bgc.cpp include/B2Warm101.h include/FrozenGate98.h include/FrozenRel100.h include/Restart10[2-5].h include/Restart10[7-9].h include/Restart110.h include/SinkBudget.h include/SinkBudget2.h include/SinkBudgetDiag.h \
  tests/unit/test_d2mgate_v5q.cpp tests/unit/test_sbdiag_s96.cpp tests/unit/test_sinkbud2_s97.cpp tests/unit/test_d2mgate_s98.cpp tests/unit/test_frz98_s98.cpp tests/unit/test_frz100_s100.cpp tests/unit/test_b2w_s101.cpp tests/unit/test_rst_s102.cpp tests/unit/test_rst_parse_s116.cpp \
  tests/unit/frzhold_unit_s100.nc.frzhold.txt tests/unit/rst_unit_s102.nc.thermal.txt tests/standalone_nx docs_src/WORK_NOTES_hg_t2.md docs_src/figures_hg_t2/hg_t2_fig220_s116_cmt05_ri.png
git add -- $(cd $WT && find docs_src/nextract/regs116 -type f -not -path "*/_aside/*" | sort)
git status --short | grep -v "^??" | wc -l
t0=$(date +%s.%N)
git commit -q -F - <<'M'
Section 116: RI candidate on local branch (not adopted): binR110 code into src/include/tests; F4/F5 + S107 restart-switch parse moved into ModelData.cpp

- src/include now hold the binR110 code (b110 Soil_Bgc, b96 Integrator, b107 Cohort, b102 ModelData, 14 headers); RI keys default-off, unchanged.
- restart_bgc_queue / restart_growingttime / restart_debug_log parsed in ModelData.cpp from model_settings (keys, defaults, validation unchanged);
  Cohort config.js reads removed (they were FATAL on the standard regression protocol). New test test_rst_parse_s116.cpp; suite 705/705.
- RI + F1-F5 (binR116b) reproduces the section-113 RIc/RIcx chain bit-for-bit. Switches-off is identical to binR91/binR85 but not to
  production 29f26b5d (pre-existing lineage difference). S108-S110 still read ./config.js lazily (open hazard).
- Second CMT (CMT05 tussock, Toolik cell): RI not carried, G5 band and organic C:N band fail; weak evidence (uncalibrated, N-saturated).
- B2a retired (staged plan moved to regs103/_aside). Scope note on litter/tissue C:N decoupling (no code). Fig 220. 0.219 core-h.
M
rc=$?; python3 -c "import time,sys; open('$T/out/N2_T_R116_C_commit.time','w').write('WALL=%.2f rc=$rc\n' % (time.time()-float(sys.argv[1])))" $t0
git log --oneline -2 | cat; git show --stat HEAD | tail -5; git status --short | grep -v "^??" | head
