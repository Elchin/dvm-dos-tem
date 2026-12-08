#!/bin/bash
# S114 final scoring of the 300-yr chains (y201-300 = extension yrs 51-150, 1-based inclusive) vs the REF300 chain; guarded scorer.
cd ~/tem-dev/hg_t2; S=src/init; D=~/tem-dev/nextract/wt/docs_src/nextract/regs114; t1=$(date +%s.%N); source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 $S/an102_s114.py $D/an102_s114_300.json F 51 150 N2_T_R112_X_REF300:1:100 N2_T_R113_E_RIcx N2_T_R113_E_C45x N2_T_R114_E_C46x 2>&1 | grep -E "WINDOW|GUARD|Error|events" | cut -c1-330
REFSITE=N2_T_R111_X_REF200+N2_T_R112_X_REF300 python3 $S/an113.py $D/an114_300.json 200 300 RI=N2_T_R113_S_RIc+N2_T_R113_E_RIcx C45=N2_T_R113_S_C45+N2_T_R113_E_C45x C46=N2_T_R114_S_C46+N2_T_R114_E_C46x 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-420
python3 - <<P
import json
a=json.load(open("$D/an102_s114_300.json")); b=json.load(open("$D/an114_300.json")); r=a["ref"]
for k,v in a.items():
    if not k.startswith("N2") or "REF" in k: continue
    t=k[-4:]; tag={"RIcx":"RI","45x":"C45","46x":"C46"}[k.split("_")[-1] if k.endswith("RIcx") else k[-3:]]; s=v["score8"]; f=b[tag]
    print(tag,"G2 DIN %+.2f%% DON %.4f"%((v["DIN"]/r["DIN"]-1)*100,v["DON"]),"failed",[x for x,y in v["gates"].items() if not y],"a",round(s["a_dU_rel"],3) if s["a_dU_rel"]==s["a_dU_rel"] else None,s["a"],"b %.3f"%s["b_CNorg_ratio"],s["b"],"c %.2f"%s["c_orgugg_ratio"],s["c"],"carried",s["carried"],"| NPP %+.1f GPP %+.1f Rh %+.1f U %+.1f SOC13 %+.1f SOC46 %+.1f"%(f["npp_vs_ref_pct"],f["gpp_vs_ref_pct"],f["rh_vs_ref_pct"],f["U_vs_ref_pct"],f["soc13_vs_ref_pct"],f["soc46_vs_ref_pct"]),"| ALD %.3f ugg %.2f closure %s res %.1e"%(v["ALD"],v["org_ugg"],v["closure"],v["res_max"]))
    print("   layerfit A/tau/exit",[(round(x["A"],1),round(x["tau"]),None if x["exit79_yr"] is None else round(x["exit79_yr"])) for x in f["fit_layers"]],"bulk fit",round(f["fit"]["A"],1),round(f["fit"]["tau"]),"end",f["traj_layers_end"],f["cn_end"],"drift %.2f"%f["Ndrift_pct_per100"],"L2-6 litter",[None if q is None else round(q,1) for q in f["litter"]["layerCN_12mo"][1:4]],"SN",v["events"])
P
bash $S/bk114.sh R score2 $t1
