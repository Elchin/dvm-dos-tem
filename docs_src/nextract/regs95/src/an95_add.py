# §95 item 3: APPROVED §8/§9 scoring (PREREG_stageB_s88 §8.2 + §9) and safety-net event counts, appended to the an92 scorer copy
def score8(o, r0):
    dU = o["implied_mineral_uptake"] / r0["implied_mineral_uptake"] - 1
    a = "improved" if dU >= 0.05 else ("worse" if dU <= -0.05 else "neutral")
    rb = o["CN_org"] / r0["CN_org"]; b = "improved" if rb <= 0.95 else ("worse" if rb >= 1.05 else "neutral")
    rc = o["org_ugg"] / r0["org_ugg"]; c = "worse" if band(o["org_ugg"]) > band(r0["org_ugg"]) + 1e-12 else ("improved" if rc >= 1.10 else "neutral")
    m = [a, b, c]; carry = bool(o["all_gates"]) and m.count("improved") >= 2 and "worse" not in m
    return {"a_dU_rel": dU, "a": a, "b_CNorg_ratio": rb, "b": b, "c_orgugg_ratio": rc, "c": c, "carried": carry}
def events(site):
    out = {}
    for f in ("integrator_safety_net.csv", "integrator_giveup_diag.csv"):
        p = S / site / "output" / f; out[f] = (sum(1 for _ in open(p)) - 1) if p.exists() else 0
    return out
R["ref"]["events"] = events(REF)
for s in SITES: R[s]["events"] = events(s); R[s]["score8"] = score8(R[s], r0); print(s, "events", R[s]["events"], "score8", R[s]["score8"], "gates failed", [a for a, v in R[s]["gates"].items() if not v])
