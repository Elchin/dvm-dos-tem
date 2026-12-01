#!/bin/bash
# M1RND (section 75). (v2: stage 1 runs already done by runM1RND.sh, whose comparison crashed on 0-d variables; this script redoes only the comparison with cmpnc2.py) Stage 1: off-identity, binP71 vs binM1RND (no TEM_ROUNDDIAG), pr20 + eq10 on two fresh sites, in parallel. Stage 2: the 1000-yr INITM eq of section 72 (pr100 + eq1000) on a fresh site with TEM_ROUNDDIAG on.
# Cap 0.05 core-h INCLUDING compile, link and unit-test CPU time (ledgerM1.py), pre-checks before each stage.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/init/ledgerM1.py; B0=$T/bins/binP71; B1=$T/bins/binM1RND; S2=$T/sites2
left() { python3 -c "print(int((0.05 - $(python3 $LG)) * 3600))"; }
run() { local bin=$1 d=$2 lim=$3 pp=$4 ee=$5 tf=$T/out/N2_T_M1RND_$6.time envs=$7 t0=$(date +%s); [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
  ( cd $d && env $envs CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $bin -f config.js -l fatal -p $pp -e $ee -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
md5sum $B0 $B1; echo "left $(left) s"
python3 src/init/cmpnc2.py $S2/N2_T_M1RND_IDA/output $S2/N2_T_M1RND_IDB/output | tee out/m1rnd_ident2.out
python3 $LG --append "stage 1b: off-identity comparison redone with the corrected comparator (runs of stage 1 unchanged)" > /dev/null; echo "used $(python3 $LG) left $(left) s"
grep -q "IDENTICAL" out/m1rnd_ident2.out || { echo "IDENTITY FAILED: stop"; exit 5; }
EST=150; [ $(left) -ge $EST ] || { echo "SKIP stage 2: est $EST s > left $(left) s"; exit 0; }
[ -e $S2/N2_T_M1RND_M1/output/restart-eq.nc ] && { echo "M1 output exists"; exit 2; }
l2=$(( $(left) - 6 )); echo "stage 2 limit $l2 s start $(date +%T)"
run $B1 $S2/N2_T_M1RND_M1 $l2 100 1000 M1 TEM_ROUNDDIAG=$T/dataN2/m1rnd_acc.txt
tail -n2 $S2/N2_T_M1RND_M1/run.log | cut -c1-150; cat out/N2_T_M1RND_M1.time
python3 $LG --append "stage 2: INITM pr100+eq1000 (fresh site M1RND_M1, binM1RND, TEM_ROUNDDIAG on), the section 72 INITM eq build" > /dev/null; echo "used $(python3 $LG) left $(left) s $(date +%T)"; echo M1DONE
