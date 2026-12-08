#!/bin/bash
# S113 final scoring: screens (y51-150 vs REF200) + 300-yr chains (y201-300 vs REF300 chain) + C45x vs RIcx G4.
cd ~/tem-dev/hg_t2; S=src/init; D=~/tem-dev/nextract/wt/docs_src/nextract/regs113; t1=$(date +%s.%N); source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 $S/an113.py $D/an113_screen.json 50 150 RIc=N2_T_R113_S_RIc C50=N2_T_R113_S_C50 C45=N2_T_R113_S_C45 C40=N2_T_R113_S_C40 2>&1 | grep -v -i warn | grep -v "return dict"
REFSITE=N2_T_R111_X_REF200+N2_T_R112_X_REF300 python3 $S/an113.py $D/an113_300.json 200 300 RI300c=N2_T_R113_S_RIc+N2_T_R113_E_RIcx C45_300=N2_T_R113_S_C45+N2_T_R113_E_C45x RI300ch=N2_T_R111_X_RI200+N2_T_R112_X_RI300 2>&1 | grep -v -i warn | grep -v "return dict"
python3 $S/an102_s113.py $D/an102_s113_300.json F 50 150 N2_T_R112_X_REF300:0:100 N2_T_R113_E_RIcx N2_T_R113_E_C45x 2>&1 | grep -v Warn | grep events | cut -c1-420
G4OFF=N2_T_R113_E_RIcx python3 $S/an102_s113.py $D/an102_s113_300_vsRIc.json F 50 150 N2_T_R113_E_RIcx N2_T_R113_E_C45x 2>&1 | grep -v Warn | grep events | cut -c1-420
python3 - <<P
import json
for f in ("an102_s113_300.json","an102_s113_300_vsRIc.json"):
  d=json.load(open("$D/"+f))
  for k,v in d.items():
    if k=="mode": continue
    print(f[11:22],k[-8:], "NPP %.2f GPP %.1f DIN %.4f DON %.4f CNorg %.1f ugg %.2f U %s Uout %s ALD %.3f"%(v["NPP"],v["GPP"],v["DIN"],v["DON"],v["CN_org"],v["org_ugg"],v["implied_mineral_uptake"],v.get("plant_N_uptake_output_total"),v["ALD"]), v.get("G4_detail"))
for f in ("an113_screen.json","an113_300.json"):
  d=json.load(open("$D/"+f))
  for k,v in d.items():
    if k=="CK": continue
    print(f[6:12], k, "layer fits A/tau/exit:", [(round(x["A"],1), round(x["tau"]), None if x["exit79_yr"] is None else round(x["exit79_yr"])) for x in v["fit_layers"]], "end", v["traj_layers_end"])
P
bash $S/bk113.sh R score3 $t1; cat out/N2_T_R113_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL", s}'
