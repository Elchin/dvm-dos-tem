#!/bin/bash
# S116 step 6: second CMT (CMT05 tussock, Toolik cell, control spin N2_T_R116_T5_K) REF vs RI, 300 yr each from copies of the T5_K eq restart,
# same keys as Toolik (REF = T1+F1-F5; RI = + d2m mode 2 target 25 + org re-init 55), binR116b; 2 cores. Then the §114 scoring (guarded an102, an113 v2) adapted by env.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; D=~/tem-dev/nextract/wt/docs_src/nextract/regs116
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
while [ ! -e out/N2_T_R116_T_runK.time ]; do sleep 5; done; tail -1 sites2/N2_T_R116_T5_K/run.log; grep -a "EXIT" sites2/N2_T_R116_T5_K/run.log
[ -s sites2/N2_T_R116_T5_K/output/restart-eq.nc ] || exit 1
t0=$(date +%s.%N); python3 $S/mk116c.py || exit 1
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
SRCSITE=N2_T_R116_T5_K python3 $S/prep116c.py T REF "{$T1,$F5}" b2 | cut -c1-40 || exit 1
SRCSITE=N2_T_R116_T5_K python3 $S/prep116c.py T RI "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
LAY=$(python3 - <<P
import netCDF4 as nc, numpy as np
d = nc.Dataset("sites2/N2_T_R116_T5_K/output/restart-eq.nc"); t = np.asarray(d["TYPEsoil"][0, 0, :]); z = np.asarray(d["DZsoil"][0, 0, :])
import sys; print("types", t[:12].tolist(), "dz", np.round(z[:12], 3).tolist(), file=sys.stderr)
o = [i for i in range(len(t)) if t[i] in (1, 2)]; m = [i for i in range(len(t)) if t[i] == 3][:3]
assert o == list(range(o[0], o[-1] + 1)) and m == list(range(m[0], m[0] + 3)); print("%d,%d,%d,%d" % (o[0], o[-1] + 1, m[0], m[0] + 3))
P
); echo "LAYERS=$LAY (Toolik CMT06 CK: 1,4,4,7)"; python3 -c "
import netCDF4 as nc, numpy as np; d=nc.Dataset('sites2/N2_T_R89_C_K/output/restart-eq.nc'); print('CK types', np.asarray(d['TYPEsoil'][0,0,:12]).tolist())"
bash $S/bk116.sh T prep2 $t0
bash $S/run116.sh bins/binR116b 1500 T:REF:300 T:RI:300
t1=$(date +%s.%N); grep -a -h "ORGREINIT\|EXIT" sites2/N2_T_R116_T_REF/run.log sites2/N2_T_R116_T_RI/run.log | cut -c1-100
echo "== screen window y51-150 (guarded an102)"; CKSITE=N2_T_R116_T5_K CMT=5 G4OFF=N2_T_R116_T_REF python3 $S/an102_s116.py $D/an102_s116_150.json F 51 150 N2_T_R116_T_REF:51:150 N2_T_R116_T_RI 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-330
echo "== final window y201-300 (guarded an102)"; CKSITE=N2_T_R116_T5_K CMT=5 G4OFF=N2_T_R116_T_REF python3 $S/an102_s116.py $D/an102_s116_300.json F 201 300 N2_T_R116_T_REF:201:300 N2_T_R116_T_RI 2>&1 | grep -E "WINDOW|GUARD|Error|events|Traceback" | cut -c1-330
for w in "50 150" "200 300"; do set -- $w; echo "== an116 years $(($1+1))-$2"; LAYERS=$LAY CKSITE=N2_T_R116_T5_K CMT=5 REFSITE=N2_T_R116_T_REF python3 $S/an116.py $D/an116_$2.json $1 $2 RI=N2_T_R116_T_RI 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-600; done
cp $S/mk116c.py $S/prep116s.py $S/rec116s.py $S/go116*.sh $S/reg116d.sh $S/prep116c.py $S/an116.py $S/an102_s116.py $D/src/ 2>/dev/null
bash $S/bk116.sh T score $t1
cat out/N2_T_R116_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL116", s}'
echo GO116C_DONE
