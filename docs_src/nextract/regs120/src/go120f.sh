#!/bin/bash
# §120: (a) an116 on the record arms (b) EXPLORATORY: deep_carbon 1 (not in the S21H record; the only route by which the d2m lever can act) REF_DC vs RI_DC, 300 yr from the same restart copy; scored with the same scorers
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; D=~/tem-dev/nextract/wt/docs_src/nextract/regs120; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
python3 $S/prep120.py D REFDC "{$DIAG,$F5,\"deep_carbon\":1}" 300 | cut -c1-30; python3 $S/prep120.py D RIDC "{$DIAG,$F5,$RI,\"deep_carbon\":1}" 300 | cut -c1-30
bash $S/run120.sh bins/binR117 900 D:REFDC:300 D:RIDC:300
for s in D_REFDC D_RIDC; do echo "$s: $(grep -a -h 'EXIT\|ORGREINIT\|FATAL' sites2/N2_T_R120_$s/run.log | tr '\n' ' ' | cut -c1-160)"; done
bash $S/bk120.sh D run $t0; t1=$(date +%s.%N); P=N2_T_R120_T_
for w in "50 150" "200 300"; do set -- $w; echo "== an116 record years $(($1+1))-$2"; LAYERS=1,5,5,8 CKSITE=N2_T_R120_K_start CMT=1 REFSITE=${P}REF python3 $S/an116.py $D/an116_$2.json $1 $2 RI=${P}RI REF=${P}REF REF0=${P}REF0 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-1200; done
Q=N2_T_R120_D_
for w in "51 150" "201 300"; do set -- $w; echo "== an102 EXPLORATORY RIDC-vs-REFDC y$1-$2"
  CKSITE=${P}REF0 CMT=1 G4OFF=${Q}REFDC python3 $S/an102_s116.py $D/an102_DC_$2.json F $1 $2 ${Q}REFDC:$1:$2 ${Q}RIDC 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-400; done
for w in "50 150" "200 300"; do set -- $w; echo "== an116 EXPLORATORY DC years $(($1+1))-$2"; LAYERS=1,5,5,8 CKSITE=N2_T_R120_K_start CMT=1 REFSITE=${Q}REFDC python3 $S/an116.py $D/an116_DC_$2.json $1 $2 RIDC=${Q}RIDC REFDC=${Q}REFDC 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-900; done
bash $S/bk120.sh D score $t1
