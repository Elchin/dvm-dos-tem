import os, re, json, numpy as np
T = os.path.expanduser("~/tem-dev/hg_t2/"); S = T + "src/"
t = open(S + "rbld/an62.py").read().split("R = {k: run(v) for k, v in NAMES.items()}")[0]; t = re.sub(r"NAMES = \{.*\}\n", "NAMES = {}\n", t); ns = {"__name__": "an62sp"}; exec(compile(t, "an62_mod", "exec"), ns)
out = {}
for k, n in (("F1", "N2_T_RBLD_S1"), ("M1", "N2_T_INITM_P1S")):
    r = ns["run"](n)
    out[k] = {a: r.get(a) for a in ("net_annual", "net_aug_aug", "net_thaw_May_Oct", "net_organic_annual", "net_organic_aug_aug", "net_organic_thaw", "NPP", "GPP", "AVLN", "ORGN", "NLOST", "NINPUT", "uptake", "org_share_gram")}
    print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in out[k].items()})
j = json.load(open(T + "dataN2/an72a.json"))["arms"]
for k in ("F1", "M1"):
    d = j[k]; out[k].update({a: d[a] for a in ("Uinorg", "Uorg", "Utot", "org_share_eco", "pft_total", "pft_org", "moss_uptake", "moss_ratio", "vasc_total", "dORGN_dt_sp", "NIN_minus_NLOST_sp", "SOC_drift", "layer_net")})
    e = d["eq"]; out[k]["eq"] = dict(dORGN_dt=e["dORGN_dt"], NIN_minus_NLOST=e["NIN_minus_NLOST"], layerCN_last100=e["layerCN_last100"], fibric_spread=e["fibric_spread"], GPP_steps=e["GPP_steps_gt10"], net_last100=e["net_last100"], gate_vals=e["gate_vals"], gates=e["gates"])
    print(k, "Uinorg %.3f Uorg %.3f Utot %.3f org share %.3f | pft_total %s | pft_org %s | moss %s | eq gates %s | layer_net %s" % (d["Uinorg"], d["Uorg"], d["Utot"], d["org_share_eco"], [round(x, 3) for x in d["pft_total"]], [round(x, 3) for x in d["pft_org"]], [round(x, 3) for x in d["moss_ratio"]], e["gates"], d["layer_net"]))
json.dump(out, open(T + "dataN2/an72c.json", "w"), indent=1, default=float)
