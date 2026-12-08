#!/bin/bash
# §122 scoring: unchanged §116 scorers (an102_s116 y51-150 / y201-300; an116 50-150 / 200-300); CMT=51; LAYERS 1,6,6,9 (S22 restart TYPEsoil 0,1,1,1,2,2,3,3,3: organic layers 1-5, mineral 6-8); CKSITE params copy = REF0
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; D=~/tem-dev/nextract/wt/docs_src/nextract/regs122; mkdir -p $D/src $D/data; t1=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
P=N2_T_R122_T_; mkdir -p sites2/N2_T_R122_K_start/output; cp sites2/${P}REF0/restart_in/restart-eq.nc sites2/N2_T_R122_K_start/output/restart-eq.nc; cp -r sites2/${P}REF0/params sites2/N2_T_R122_K_start/params
run() { CKSITE=${P}REF0 CMT=51 G4OFF=$3 python3 $S/an102_s116.py $D/data/an102_$1_$2.json F $4 $5 $3:$4:$5 $6 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-420; }
for w in "51 150" "201 300"; do set -- $w; echo "== OI vs REF y$1-$2"; run OIvsREF $2 ${P}REF $1 $2 ${P}OI; echo "== REF vs REF0 y$1-$2"; run REFvsREF0 $2 ${P}REF0 $1 $2 ${P}REF; echo "== OI vs REF0 y$1-$2"; run OIvsREF0 $2 ${P}REF0 $1 $2 ${P}OI; done
for w in "50 150" "200 300"; do set -- $w; echo "== an116 years $(($1+1))-$2"; LAYERS=1,6,6,9 CKSITE=N2_T_R122_K_start CMT=51 REFSITE=${P}REF python3 $S/an116.py $D/data/an116_$2.json $1 $2 OI=${P}OI REF=${P}REF REF0=${P}REF0 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-1300; done
bash $S/bk122.sh T score $t1
