import json
D = "/workspace/hg/nloss/data79/"
for tag, f, a, b in (("F1", "g_F1", "N2_T_R78_FA", "N2_T_R78_FB"), ("INITA", "g_INITA", "N2_T_R79_IA", "N2_T_R79_IB"), ("B6", "g_B6", "N2_T_R79_BA", "N2_T_R79_BB")):
    R = json.load(open(D + f + ".json")); A, B = R[a], R[b]; ga, gb = A["gate_eq"], B["gate_eq"]
    print("==", tag)
    for k in ("NPP", "GPP", "VEGC", "VEGNTOT", "LAI", "SOC", "ORGN", "AVLN", "NETNMIN", "NLOST", "org_share", "ORGN_slope_last200_gN_per_yr"):
        x, y = ga[k], gb[k]; print("  %-30s %12.4f %12.4f  %+9.4f  %+7.2f%%" % (k, x, y, y - x, 100 * (y - x) / x if x else 0))
    na, nb = A["netnmin_org_eq"]["mean_Aug2Aug_L1_5"], B["netnmin_org_eq"]["mean_Aug2Aug_L1_5"]; print("  NETNMIN L1-5 Aug-Aug           %12.4f %12.4f  %+9.4f  %+7.2f%%" % (na, nb, nb - na, 100 * (nb - na) / na))
    for k in ("closure_eq", "C_eq", "N_cum_eq_restart", "water", "energy", "layers_eq"): print("  ", k, "A", {x: (round(v, 6) if isinstance(v, float) else v) for x, v in A[k].items() if not isinstance(v, dict)} if k != "water" else A[k], "| B", {x: (round(v, 6) if isinstance(v, float) else v) for x, v in B[k].items() if not isinstance(v, dict)} if k != "water" else B[k])
    for k in ("closure_sp", "C_sp", "layers_sp"):
        if k in A: print("  ", k, "A", {x: v for x, v in A[k].items() if not isinstance(v, (dict, list))}, "| B", {x: v for x, v in B[k].items() if not isinstance(v, (dict, list))})
    print("   pool deep-layer AVLN by year A", {y: round(v["avln"], 3) for y, v in A["pool_eq"]["deep_max_layer_by_year"].items()}); print("   pool deep-layer AVLN by year B", {y: round(v["avln"], 3) for y, v in B["pool_eq"]["deep_max_layer_by_year"].items()})
    for w, v in R["score"].items(): print("  ", w, {k: "%+.3f %s" % (x["d"], x["verdict"]) for k, x in v.items()})
    print("   thermal A eq ALD %.3f T5 JJA %.2f | B ALD %.3f T5 JJA %.2f" % (A["therm_eq"]["ALD"], A["therm_eq"]["T005_JJA"], B["therm_eq"]["ALD"], B["therm_eq"]["T005_JJA"]))
