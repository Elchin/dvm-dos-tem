#!/bin/bash
# §87 item 2 identity: same inputs through binR85 (before) and binR87 (after the log-only warning). A = in-process pr10/eq12/sp1 (restart with bnf vars; nc eq+sp outputs on), B = fresh sp from a restart WITHOUT the bnf_* vars (copy of the §86 D_B3 site; warning expected from binR87 only). Compares every output file byte for byte (cmp), run.log without the warning line, and shows the warning. Books N2_T_R87_W_<step>.time.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; S=$T/sites2
t0=$(date +%s.%N)
mk() { src=$1; dst=$2; [ -e $dst ] && { echo "exists $dst"; exit 3; }; mkdir $dst; cp -r $src/params $src/norg $dst/; cp $src/spec.csv $dst/; [ -d $src/restart_in ] && cp -r $src/restart_in $dst/restart_in; mkdir $dst/output
  python3 - $src $dst <<'P'
import sys, json, re
src, dst = sys.argv[1:3]; cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", open(src + "/config.js").read().replace(src, dst))); io = cfg["IO"]
for st in ("eq", "sp"): io["output_nc_" + st] = 1
open(dst + "/config.js", "w").write(json.dumps(cfg, indent=2))
P
}
mk $S/N2_T_R86_D_A $S/N2_T_R87_W_A85; mk $S/N2_T_R86_D_A $S/N2_T_R87_W_A87; mk $S/N2_T_R86_D_B3 $S/N2_T_R87_W_B85; mk $S/N2_T_R86_D_B3 $S/N2_T_R87_W_B87
bash src/init/bk87.sh W prepsites $t0
go() { d=$S/N2_T_R87_W_$1; bn=$2; shift 2; ( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 60 $bn -f config.js -l warn "$@" -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); }
t=$(date +%s.%N); go A85 $T/bins/binR85 -p 10 -e 12 -s 1; bash src/init/bk87.sh W runA85 $t
t=$(date +%s.%N); go A87 $T/bins/binR87 -p 10 -e 12 -s 1; bash src/init/bk87.sh W runA87 $t
t=$(date +%s.%N); go B85 $T/bins/binR85 -p 0 -e 0 -s 1; bash src/init/bk87.sh W runB85 $t
t=$(date +%s.%N); go B87 $T/bins/binR87 -p 0 -e 0 -s 1; bash src/init/bk87.sh W runB87 $t
t=$(date +%s.%N)
for p in A B; do a=$S/N2_T_R87_W_${p}85/output; b=$S/N2_T_R87_W_${p}87/output; n=0; bad=0
  for f in $(ls $a); do case $f in config_record.js) continue;; esac; n=$((n+1)); cmp -s $a/$f $b/$f || { bad=$((bad+1)); echo "DIFF $p $f"; }; done
  echo "$p: $n output files compared, $bad differ; files only in 87: $(comm -13 <(ls $a) <(ls $b) | tr '\n' ' ')"
  echo "$p run.log (85 vs 87, bnf warning line removed): $(diff <(grep -v 'lacks the BNF' $S/N2_T_R87_W_${p}85/run.log) <(grep -v 'lacks the BNF' $S/N2_T_R87_W_${p}87/run.log) | wc -l) differing lines; EXIT 85: $(tail -n1 $S/N2_T_R87_W_${p}85/run.log) 87: $(tail -n1 $S/N2_T_R87_W_${p}87/run.log)"
  echo "$p warning lines in 85: $(grep -c 'lacks the BNF' $S/N2_T_R87_W_${p}85/run.log), in 87: $(grep -c 'lacks the BNF' $S/N2_T_R87_W_${p}87/run.log)"
done
grep 'lacks the BNF' $S/N2_T_R87_W_B87/run.log | head -2
bash src/init/bk87.sh W cmp $t
echo "used $(python3 src/init/ledgerR87.py WARN)"
