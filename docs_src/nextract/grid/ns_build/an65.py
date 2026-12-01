#!/usr/bin/env python3
"""Section 65 GRID analysis (read-only on outputs): eq convergence (section 61 gates + |dORGN/dt|<=0.02 and |NIN-NLOST|<=0.02), sp200 scoring (years 150-199) and N budget, per arm vs F1 (N2_T_RBLD_F1 / RBLD_S1).
Derived from an62eq.py (eq gates), an62.py (sp metrics) and an63.py (budget): their code is exec'd with the arm names swapped, so the definitions are identical to sections 62-63.   -> dataN2/an65eq.json, an65sp.json, an65.json"""
import json, os, re, sys, numpy as np
T = os.path.expanduser("~/tem-dev/hg_t2/"); S = T + "src/"; ARMS = [a for a in ("B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8") if os.path.exists(T + f"sites2/N2_T_GRID_{a}S/output/restart-sp.nc")]
EQN = ["RBLD_F1"] + [f"GRID_{a}" for a in ARMS]; SPN = {"F1": "N2_T_RBLD_S1", **{a: f"N2_T_GRID_{a}S" for a in ARMS}}
# ---------- eq convergence: an62eq.py with the arm list swapped (output path changed)
t = open(S + "rbld/an62eq.py").read().replace('N2_T_RBLD_{arm}', 'N2_T_{arm}').replace('("F1", "F0")', 'tuple(EQN)').replace("dataN2/an62eq.json", "dataN2/an65eq.json")
t = t.replace("print(", "(lambda *a, **k: None)(") ; ns = {"EQN": EQN, "__name__": "an62eq"}; exec(compile(t, "an62eq_mod", "exec"), ns); EQ = ns["R"]
# ---------- sp metrics: an62.py run() with NAMES swapped
t = open(S + "rbld/an62.py").read().split("R = {k: run(v) for k, v in NAMES.items()}")[0]; t = re.sub(r"NAMES = \{.*\}\n", "NAMES = SPN\n", t); ns2 = {"SPN": SPN, "__name__": "an62sp"}; exec(compile(t, "an62_mod", "exec"), ns2)
SP = {k: ns2["run"](v) for k, v in SPN.items()}
# ---------- budget: an63.py budget() function only
import ast; src = open(S + "nbudget/an63.py").read(); tree = ast.parse(src); keep = [n for n in tree.body if isinstance(n, (ast.Import, ast.FunctionDef)) or (isinstance(n, ast.Assign) and n.lineno <= 12)]
ns3 = {}; exec(compile(ast.Module(body=keep, type_ignores=[]), "an63_mod", "exec"), ns3)
BG = {k: ns3["budget"](v, "sp", 150, 200, 200) for k, v in SPN.items()}
# ---------- run-log summaries (give-ups, safety nets) for eq and sp
def summ(path):
    x = open(path, errors="ignore").read(); g = re.search(r"veg_giveups_pft=([\d,]+)", x); s = re.search(r"soil_safetynet_events=(\d+)", x); v = re.search(r"veg_integrator_giveups=(\d+)", x)
    return dict(veg_giveups_pft=[int(a) for a in g.group(1).split(",")][:7] if g else None, soil_safetynet=int(s.group(1)) if s else None, veg_integrator_giveups=int(v.group(1)) if v else None, exit0="EXIT=0" in x)
TG = np.array([0.041, 1.758, 0.382, 0.089, 0.010, 0.033, 0.012]); OUT = {"arms": {}}
for k in ["F1"] + ARMS:
    sp, bg = SP[k], BG[k]; eqk = EQ["RBLD_F1" if k == "F1" else f"GRID_{k}"]; u = bg["uptake"]; pt = np.array(u["pft_total"])
    gl = summ(T + f"sites2/N2_T_{'RBLD_F1' if k == 'F1' else 'GRID_' + k}/run.log"); gs = summ(T + f"sites2/{SPN[k]}/run.log")
    d = dict(net_min=sp["net_annual"], org_share_eco=u["org_share_all"], moss_uptake=pt[4:7].tolist(), moss_ratio=(pt[4:7] / TG[4:7]).tolist(), vasc_total=float(pt[:4].sum()), vasc_ratio=float(pt[:4].sum() / 2.275),
             AVLN=sp["AVLN"], AVLN_ratio=sp["AVLN"] / 0.48, NPP=sp["NPP"], GPP=sp["GPP"], sedge_NPP=sp["NPP_pft"][1], NPP_pft=sp["NPP_pft"], SOC=sp["SOC"], SOC_drift=sp["SOC_drift"], NLOST=sp["NLOST"], NINPUT=sp["NINPUT"],
             Uinorg=u["inorganic"], Uorg=u["organic"], Utot=u["total"], pft_total=pt.tolist(), pft_org=u["pft_org"], dORGN_dt_sp=bg["stores"]["dORGN_dt"], NIN_minus_NLOST_sp=sp["NINPUT"] - sp["NLOST"], ORGN=sp["ORGN"],
             closure=dict(AVLN_maxabs=bg["closure"]["AVLN"]["maxabs"], TOTAL_maxabs=bg["closure"]["TOTAL_store"]["maxabs"], N_resid_max=sp["N_resid_max"], C_resid_max=sp["C_resid_max"]),
             eq=dict(gates={a: b["pass_"] for a, b in eqk["gates"].items()}, gate_vals={a: b["value"] for a, b in eqk["gates"].items()}, dORGN_dt=eqk["ORGN"]["slope_gN_yr"], NIN_minus_NLOST=eqk["ORGN"]["NINPUT_minus_NLOST"],
                     closure_ORGN=abs(eqk["ORGN"]["slope_gN_yr"]) <= 0.02, closure_inout=abs(eqk["ORGN"]["NINPUT_minus_NLOST"]) <= 0.02, net_blocks=eqk["net"]["blocks"], AVLN_blocks=eqk["AVLN"]["blocks"], GPP_blocks=eqk["GPP"]["blocks"], ORGN_blocks=eqk["ORGN"]["blocks"],
                     layerCN_last100=[eqk["layerCN"][str(i)]["mean_last100"] for i in range(1, 6)], fibric_spread=eqk["fibric_spread"], GPP_steps_gt10=eqk["GPP"]["steps_gt10pct_all_eq"], net_last100=eqk["net"]["blocks"][-1], org_share_last100=eqk["org_share_last100"], N_resid_max_last300=eqk["N_resid_max_last300"]),
             giveups_eq=gl, giveups_sp=gs, cnn_diag=sp["cnn_diag"], layer_net=sp.get("net_layer_annual"))
    # expert gates (sp 150-199)
    d["gates"] = dict(net_min_0p3_0p9=0.3 <= d["net_min"] <= 0.9, org_share_0p82_pm0p07=abs(d["org_share_eco"] - 0.82) <= 0.07, moss_x2=all(0.5 <= r <= 2 for r in d["moss_ratio"]), vasc_pm35=abs(d["vasc_ratio"] - 1) <= 0.35, AVLN_pm30=abs(d["AVLN_ratio"] - 1) <= 0.30,
                      inputs_0p1_0p25=0.1 <= d["NINPUT"] <= 0.25, closure_ORGN=abs(d["dORGN_dt_sp"]) <= 0.02, closure_inout=abs(d["NIN_minus_NLOST_sp"]) <= 0.02, no_new_giveups=(gs["veg_integrator_giveups"] or 0) <= (summ(T + "sites2/N2_T_RBLD_S1/run.log")["veg_integrator_giveups"] or 0) and (gs["soil_safetynet"] or 0) <= (summ(T + "sites2/N2_T_RBLD_S1/run.log")["soil_safetynet"] or 0))
    OUT["arms"][k] = d
OUT["targets"] = TG.tolist(); json.dump(OUT, open(T + "dataN2/an65.json", "w"), indent=1, default=float)
f = lambda x, n=3: "%.*f" % (n, x)
print("arm  net  orgsh moss_ratio(L/F/S)  vasc  AVLN  NPP  GPP  sedgeNPP  SOCdrift  NLOST  NIN  Uinorg | eq: dORGN/dt  NIN-NLO  net_last100  fails | sp dORGN  NIN-NLO | gates(sp) failed | giveups eq/sp")
for k, d in OUT["arms"].items():
    print(k, f(d["net_min"]), f(d["org_share_eco"]), [f(x, 2) for x in d["moss_ratio"]], f(d["vasc_total"]), f(d["AVLN"]), f(d["NPP"], 1), f(d["GPP"], 1), f(d["sedge_NPP"], 1), f(d["SOC_drift"], 2), f(d["NLOST"]), f(d["NINPUT"]), f(d["Uinorg"]), "| eq", f(d["eq"]["dORGN_dt"]), f(d["eq"]["NIN_minus_NLOST"]), f(d["eq"]["net_last100"]), [a for a, b in d["eq"]["gates"].items() if not b],
          "| sp", f(d["dORGN_dt_sp"]), f(d["NIN_minus_NLOST_sp"]), "| failed", [a for a, b in d["gates"].items() if not b], "|", d["giveups_eq"]["veg_integrator_giveups"], d["giveups_eq"]["soil_safetynet"], d["giveups_sp"]["veg_integrator_giveups"], d["giveups_sp"]["soil_safetynet"])
