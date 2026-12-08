import json, sys
D = "/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs120/"
def f(x):
    if isinstance(x, float): return "%.5g" % x
    if isinstance(x, dict): return "{" + ",".join("%s:%s" % (k, f(v)) for k, v in list(x.items())[:6]) + "}"
    if isinstance(x, list): return "[" + ",".join(f(v) for v in x[:6]) + "]"
    return str(x)
for w in ("150", "300"):
    for nm in ("RIvsREF", "REFvsREF0", "RIvsREF0"):
        d = json.load(open(D + "an102_%s_%s.json" % (nm, w))); k = [x for x in d if x.startswith("N2_T_R120")][0]; r = d[k]; ref = d[d["ref"]] if isinstance(d.get("ref"), str) and d["ref"] in d else None
        print("==", nm, w, "ref key:", d.get("ref"), "| keys", [x for x in d][:6])
        for key in ("DIN", "DON", "NINPUT", "NLOST", "NPP", "GPP", "ALD", "CN_org", "CN_min", "org_ugg", "plant_N_uptake_output_total", "implied_mineral_uptake", "soilC_drift", "soilN_drift", "closure"):
            print("  ", key, f(r.get(key)), "| ref", f(ref.get(key)) if ref else "-")
        print("   gates", {k2: v for k2, v in (r.get("gates") or {}).items()} if "gates" in r else [x for x in r if "gate" in x.lower() or "score" in x.lower()])
        for key in [x for x in r if x in ("gates", "score8", "gates_failed")]: print("  ", key, f(r[key]))
