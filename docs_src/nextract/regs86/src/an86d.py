#!/usr/bin/env python3
"""§86 item 1 analysis: compares, field by field and exactly (%.17g text), the dump of the sp year of the in-process run (last 365 days of N2_T_R86_D_A/snowdump.txt) with a fresh-process run from A's restart (site N2_T_R86_D_<X>, default B; B2 = restart without the 6 variables an X3-written restart lacks). S line = start of each day; R line = snow surface flux (snow days only). usage: an86d.py OUT.json [B|B2]"""
import sys, json
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; X = sys.argv[2] if len(sys.argv) > 2 else "B"
SN = ["isSnow", "tem", "dz", "rho", "age", "ice", "liq", "extramass", "dsmass", "swthfl", "nirr", "fpcsum"]; PN = ["lai", "fpc", "vegcov", "unnormleaf", "fleaf", "foliagemx", "eetmx", "tran"]; RN = ["albvis", "insw", "rn", "tdrv", "swesum", "sublim"]
def load(p):
    S = {}; R = {}; last = None
    for l in open(p).read().splitlines():
        t = l.split("|"); h = t[0].split()
        if h[0] == "S":
            d = dict(zip(SN, h[2:]))
            for q in t[1:]:
                q = q.split()
                for n, v in zip(PN, q[1:]): d[f"pft{q[0]}_{n}"] = v
            S[int(h[1])] = d
        else: R[int(h[1])] = dict(zip(RN, h[2:]))
    return S, R
def last365(S, R):
    c = sorted(S)[-365:]; o = c[0]; return {k - o: S[k] for k in c}, {k - o: R[k] for k in R if k in S and k >= o}
A = last365(*load(T / "N2_T_R86_D_A/snowdump.txt")); B = last365(*load(T / f"N2_T_R86_D_{X}/snowdump.txt"))
out = {"site": X, "S_days": [len(A[0]), len(B[0])], "R_days": [len(A[1]), len(B[1])], "R_only_in_A": sorted(set(A[1]) - set(B[1]))[:10], "R_only_in_B": sorted(set(B[1]) - set(A[1]))[:10], "first_by_field": {}}
for kind, i in (("S", 0), ("R", 1)):
    for d in sorted(set(A[i]) & set(B[i])):
        for f in A[i][d]:
            if A[i][d][f] != B[i][d].get(f):
                k = f"{kind}.{f}"
                if k not in out["first_by_field"]: out["first_by_field"][k] = [d, A[i][d][f], B[i][d].get(f)]
out["first_by_field"] = dict(sorted(out["first_by_field"].items(), key=lambda kv: kv[1][0]))
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(X, "S days", out["S_days"], "R days", out["R_days"], "R only in A", out["R_only_in_A"], "R only in B", out["R_only_in_B"])
for k, v in list(out["first_by_field"].items())[:30]: print(k, "first day", v[0], "A", v[1], "B", v[2])
