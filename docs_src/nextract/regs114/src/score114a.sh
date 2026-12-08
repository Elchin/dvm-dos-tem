#!/bin/bash
# S114 screen scoring: y51-150 (1-based inclusive) vs REF200, guarded scorer; plus guard self-test and rescoring of the S113 window.
cd ~/tem-dev/hg_t2; S=src/init; D=~/tem-dev/nextract/wt/docs_src/nextract/regs114; mkdir -p $D/src $D/data $D/_aside; t1=$(date +%s.%N); source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
echo "--- guard self-test (expect GUARD exit)"; python3 $S/an102_s114.py /tmp/x.json F 0 100 N2_T_R111_X_REF200 N2_T_R113_S_RIc 2>&1 | grep -E "GUARD|WINDOW"; python3 $S/an102_s114.py /tmp/x.json F 51 250 N2_T_R111_X_REF200:51:250 N2_T_R113_S_RIc 2>&1 | grep -E "GUARD|WINDOW"
A="N2_T_R113_S_RIc N2_T_R113_S_C50 N2_T_R113_S_C45 N2_T_R113_S_C40 N2_T_R114_S_C46 N2_T_R114_S_C47 N2_T_R114_S_C48 N2_T_R114_S_C52"
python3 $S/an102_s114.py $D/an102_s114_screen.json F 51 150 N2_T_R111_X_REF200 $A 2>&1 | grep -E "WINDOW|GUARD|Error"
python3 $S/an113.py $D/an114_screen.json 50 150 RIc=N2_T_R113_S_RIc C50=N2_T_R113_S_C50 C45=N2_T_R113_S_C45 C40=N2_T_R113_S_C40 C46=N2_T_R114_S_C46 C47=N2_T_R114_S_C47 C48=N2_T_R114_S_C48 C52=N2_T_R114_S_C52 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-330
python3 - <<P
import json
a=json.load(open("$D/an102_s114_screen.json")); b=json.load(open("$D/an114_screen.json")); r=a["ref"]
print("arm  DINpct  gates_failed  a/b/c  carried | NPP% GPP% SOC46% | L3 fit A/tau/exit | end L1-3")
for k,v in a.items():
    if not k.startswith("N2") or k==  "N2_T_R111_X_REF200": continue
    t={"RIc","C50","C45","C40","C46","C47","C48","C52"}; tag=[x for x in t if k.endswith("_"+x)][0]; s=v["score8"]; f=b[tag]["fit_layers"][2]
    print(tag, "%+.2f"%((v["DIN"]/r["DIN"]-1)*100), [x for x,y in v["gates"].items() if not y], s["a"],s["b"],s["c"], s["carried"], "|", "%+.1f %+.1f %+.1f"%(b[tag]["npp_vs_ref_pct"],b[tag]["gpp_vs_ref_pct"],b[tag]["soc46_vs_ref_pct"]), "|", round(f["A"],1), round(f["tau"]), f["exit79_yr"], b[tag]["traj_layers_end"], "DON %.4f"%v["DON"], "sn", v["events"])
P
bash $S/bk114.sh R score1 $t1
