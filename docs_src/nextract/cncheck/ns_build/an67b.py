#!/usr/bin/env python3
"""Section 67 (2): regime-jump diagnosis of the moss-on 1000-yr eq builds B5-B8 (+ moss-off B1/B2/B4 for contrast) from existing yearly eq output. Read-only."""
import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/"); PFT = ["Decid","Sedge","Grass","Forb","Lichen","Feather","Sphag"]
def get(arm, v):
    d = Dataset(T + f"sites2/N2_T_GRID_{arm}/output/{v}_yearly_eq.nc"); a = np.array(d.variables[v][:], dtype=float); a[a < -1e30] = np.nan; return a[..., 0, 0]
def load(arm):
    D = {}
    for v in ["GPP","NPP","VEGC","LAI","SHLWC","DEEPC","MINEC","NIMMOB","NLOST","NINPUT","ORGN","RHSOM","VEGNTOT"]: D[v] = get(arm, v)
    for v in ["AVLN","NETNMIN","ORGN","SOMA","SOMRAWC"]: D[v + "_s"] = get(arm, v).sum(1)
    up = get(arm, "NUPTAKEST")[:, :7] + get(arm, "NUPTAKELAB")[:, :7]; D["UP"] = up; D["UPORG"] = get(arm, "NUPTAKEORG")[:, :7]
    D["AVLN_l"] = get(arm, "AVLN"); D["NET_l"] = get(arm, "NETNMIN"); D["AVLN"] = D["AVLN_s"]; D["NETNMIN"] = D["NETNMIN_s"]; D["ORGN"] = D["ORGN_s"]
    return D
def box(x, n): return np.convolve(x, np.ones(n) / n, mode="same")
J = {"B5": 290, "B6": 600, "B7": 725, "B8": 950}; R = {}
for arm in ["B1","B2","B4","B5","B6","B7","B8"]:
    D = load(arm); up = D["UP"]; vasc = up[:, :4].sum(1); gv = up[:, 2] + up[:, 3] + up[:, 0]
    # jump detector on grass+forb+decid uptake: max |mean(next 25) - mean(prev 25)|
    s = np.array([abs(np.nanmean(gv[i:i+25]) - np.nanmean(gv[i-25:i])) if 25 <= i < 975 else 0 for i in range(1000)]); j = int(np.argmax(s))
    R[arm] = dict(jump_year=j, jump_size=float(s[j]), D={k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in D.items() if k not in ("AVLN_l", "NET_l")})
    print(f"\n=== {arm}: detected shift of grass+forb+decid uptake at y{j} (size {s[j]:.3f} g N m-2 yr-1)")
    def m(x, a, b): return np.nanmean(x[a:b], axis=0)
    a0, a1, b0, b1 = max(j - 40, 0), max(j - 5, 1), min(j + 5, 995), min(j + 45, 1000)
    print("   before(y%d-%d) -> after(y%d-%d):" % (a0, a1, b0, b1))
    for k in ["GPP","NPP","LAI","VEGC","AVLN","NETNMIN","NIMMOB","NLOST","SHLWC","DEEPC","MINEC","ORGN","RHSOM","VEGNTOT"]:
        x = D[k]; print(f"   {k:8s} {m(x,a0,a1):10.3f} -> {m(x,b0,b1):10.3f}")
    for i, n in enumerate(PFT): print(f"   uptake {n:8s} {m(up[:,i],a0,a1):7.3f} -> {m(up[:,i],b0,b1):7.3f}   org {m(D['UPORG'][:,i],a0,a1):7.3f} -> {m(D['UPORG'][:,i],b0,b1):7.3f}")
json.dump({k: dict(jump_year=v["jump_year"], jump_size=v["jump_size"]) for k, v in R.items()}, open(T + "dataN2/an67b_jumps.json", "w"))
np.savez_compressed(T + "dataN2/an67b_series.npz", **{f"{a}_{k}": np.array(v) for a, r in R.items() for k, v in r["D"].items()})
