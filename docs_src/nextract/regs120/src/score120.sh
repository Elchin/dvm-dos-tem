#!/bin/bash
# §120 scoring: guarded an102_s116 (windows y51-150 / y201-300) and an116 (50-150 / 200-300), unchanged scorers; env CKSITE = REF0 (params copy, CMT=1), LAYERS 1,5,5,8 (S21H restart TYPEsoil 0,1,1,2,2,3,3,3: organic 1-4, mineral 5-7).
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; D=~/tem-dev/nextract/wt/docs_src/nextract/regs120; mkdir -p $D/src; t1=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
P=N2_T_R120_T_
for arm in REF RI; do for w in "51 150" "201 300"; do set -- $w
  echo "== an102 $arm-vs-REF y$1-$2"; [ $arm = REF ] && continue
  CKSITE=${P}REF0 CMT=1 G4OFF=${P}REF python3 $S/an102_s116.py $D/an102_${arm}vsREF_$2.json F $1 $2 ${P}REF:$1:$2 ${P}$arm 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-330
done; done
for w in "51 150" "201 300"; do set -- $w; echo "== an102 RI-vs-REF0 y$1-$2"
  CKSITE=${P}REF0 CMT=1 G4OFF=${P}REF0 python3 $S/an102_s116.py $D/an102_RIvsREF0_$2.json F $1 $2 ${P}REF0:$1:$2 ${P}RI 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-330
  echo "== an102 REF-vs-REF0 y$1-$2"
  CKSITE=${P}REF0 CMT=1 G4OFF=${P}REF0 python3 $S/an102_s116.py $D/an102_REFvsREF0_$2.json F $1 $2 ${P}REF0:$1:$2 ${P}REF 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-330
done
for w in "50 150" "200 300"; do set -- $w; echo "== an116 years $(($1+1))-$2"; LAYERS=1,5,5,8 CKSITE=${P}REF0 CMT=1 REFSITE=${P}REF python3 $S/an116.py $D/an116_$2.json $1 $2 RI=${P}RI REF=${P}REF REF0=${P}REF0 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-700; done
bash $S/bk120.sh T score $t1
