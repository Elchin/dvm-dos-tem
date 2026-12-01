#!/usr/bin/env python3
"""§88 B1 screen ranking exactly as pre-registered in b1_prereg88.json (PROVISIONAL). usage: rankB88.py dataN88_b1_screen.json OUT.json"""
import sys, json
R = json.load(open(sys.argv[1])); K = R["K"]; out = {}
for t, o in R.items():
    if t == "K": continue
    nm = o["netmin"]["L1_5_output"]; r = {}
    r["gates"] = {"closure": o["closure"] == "closed" and abs(o["res_mean"]) <= 1e-4 and o["res_max"] <= 1e-3, "L1": bool(o["L1"]), "GPP>=33": o["GPP"] >= 33, "LAI>=0.10": o["LAI"] >= 0.10,
                  "GPP": abs(o["GPP"] / K["GPP"] - 1) <= 0.20, "NPP": abs(o["NPP"] / K["NPP"] - 1) <= 0.20, "ALD<=5cm": abs(o["ALD"] - K["ALD"]) <= 0.05}
    r["review"] = {"GPP": abs(o["GPP"] / K["GPP"] - 1) > 0.10, "NPP": abs(o["NPP"] / K["NPP"] - 1) > 0.10, "ALD2-5cm": 0.02 < abs(o["ALD"] - K["ALD"]) <= 0.05}
    r["pass_gates"] = all(r["gates"].values())
    r["targets"] = {"DON": 0.0432 <= o["DON"] <= 0.0528, "DIN<=0.02": o["DIN"] <= 0.02, "total_export": 0.05 <= o["NLOST"] <= 0.07, "inputs": 0.10 <= o["NINPUT"] <= 0.20, "netmin": 0.38 <= nm <= 0.46}
    r["n_targets"] = sum(r["targets"].values()); r["key"] = [-r["n_targets"], abs(nm - 0.42), abs(o["DIN"] - 0.01)]; out[t] = r
rank = sorted([t for t in out if out[t]["pass_gates"]], key=lambda t: out[t]["key"])
res = {"rank": rank, "top3": rank[:3], "per_sample": out}; json.dump(res, open(sys.argv[2], "w"), indent=1)
print("gate failures:", {t: [k for k, v in out[t]["gates"].items() if not v] for t in out if not out[t]["pass_gates"]})
for i, t in enumerate(rank[:8]): print(i + 1, t, out[t]["n_targets"], [k for k, v in out[t]["targets"].items() if v], "|nm-0.42|=%.3f DIN=%.4f" % (out[t]["key"][1], R[t]["DIN"]))
print("top3", rank[:3])
