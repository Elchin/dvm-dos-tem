#!/usr/bin/env python3
"""Section 57: model cold-season soil heterotrophic respiration (RHSOM monthly, N2_T_RHF_A = rh_frozen_mode 0, N2_T_RHF_B = mode 1; years 150-199 of sp200)
for several cold-season windows, to compare with published winter CO2 efflux (g C m-2 per season). Read-only, no model runs."""
import json, numpy as np
src = open("/home/" + __import__("getpass").getuser() + "/tem-dev/hg_t2/src/rhf/an54.py").read().split("def run(name):")[0]
exec(src)
def monthly(name):
    d = S2 / name
    a = raw(d, "RHSOM", "monthly")[0][:NY * 12]; a = (np.nansum(a.reshape(NY * 12, -1), 1) if a.ndim > 1 else a).reshape(NY, 12)
    return a[Y0:Y1]
W = {"Nov-Apr": [10, 11, 0, 1, 2, 3], "Oct-Apr (Natali 2019 definition)": [9, 10, 11, 0, 1, 2, 3], "Oct-May (snow-covered season)": [9, 10, 11, 0, 1, 2, 3, 4],
     "Sep-May (Euskirchen 2012 definition)": [8, 9, 10, 11, 0, 1, 2, 3, 4], "Dec-Mar (deep winter)": [11, 0, 1, 2], "Jan-Apr (late winter, snow-diffusion era)": [0, 1, 2, 3]}
O = {"years_idx": [int(Y0), int(Y1 - 1)], "windows": {}}
for nm, lab in (("N2_T_RHF_A", "mode0"), ("N2_T_RHF_B", "mode1")):
    m = monthly(nm); ann = float(m.sum(1).mean())
    O[lab] = {"run": nm, "monthly_mean_gC": m.mean(0).tolist(), "monthly_sd": m.std(0).tolist(), "annual": ann,
              "windows": {k: {"gC": float(m[:, ix].sum(1).mean()), "sd": float(m[:, ix].sum(1).std()), "share": float(m[:, ix].sum(1).mean() / ann)} for k, ix in W.items()}}
    print(lab, nm, "annual", round(ann, 2)); [print("   ", k, round(v["gC"], 1), "+-", round(v["sd"], 2), f'{100*v["share"]:.0f}%') for k, v in O[lab]["windows"].items()]
    print("   monthly Jan..Dec", [round(x, 2) for x in m.mean(0)])
json.dump(O, open(str(S2.parent / "dataN2/an57.json"), "w"), indent=1)
