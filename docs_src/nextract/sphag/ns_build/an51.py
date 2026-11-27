#!/usr/bin/env python3
"""Section 51 (read-only, 0 core-h): why CMT06 'Sphag' (PFT 6) leaf C:N is above demand (realised/demand 1.14 at
veg_rm_n_release 0, 1.55 at 1). Inputs: only outputs already used in sections 48-50 (N2_T_VRN_A/B monthly per-part
VEGC/VEGNSTR/NPP/NRESORB, yearly NUPTAKEST/NUPTAKELAB/NUPTAKEORG/INNPP/GPP, run.log NSB/NORG/NSTARVE lines; demand
C:N from an50.json = section 48 CNV_B restart vegC2N, as in section 50). Years 78-127 (last 50 complete of 128).
Monthly strN bookkeeping for the single leaf part, start-of-month state X0 = previous month end:
  litter      L  = cfall_l * N0  (C leaves at cfall*C0; with nfall 0.514 > cfall 0.0854 ltrfaln is capped at
                                  ltrfalc/(C0/N0), so legacy resorption is 0 and litter N leaves at tissue C:N)
  growth      G  = max(NPP,0)/c2neven  (every allocation branch of deltanfeed gives new tissue the demand C:N)
  release     R  = NRESORB (B; = rmNRelease since legacy resorption is 0; A: 0)
  residual    X  = dN - (G - L - R) : N that left (X<0) or entered (X>0) strN without the matching C.
The C side is checked the same way: litter C implied = NPP - dC vs cfall*C0.
-> dataN2/an51.json"""
import json
from pathlib import Path
import numpy as np
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
exec((T / "src/vegrmn/an50.py").read_text().split("def gu(")[0].split("with nc.Dataset(S2 / \"N2_T_CNV_B")[0])
A50 = json.load(open(T / "dataN2/an50.json")); CFALL, NFALL = 0.085413, 0.514000; IP = 6
c2n = A50["B"]["c2neven"][0][IP]; print("NY", NY, "Y0", Y0, "sphag leaf demand C:N", c2n, "(cnevenbl 66.09 x 1.1575 =", 66.09 * 1.1575, ")")
def mon(d, v):
    a, dm = raw(d, v, "monthly"); return a[:NY * 12, 0, IP]
def nsb(d):
    up1 = np.zeros(NY * 12); up2 = np.zeros(NY * 12); gu6 = np.zeros(NY * 12)
    for l in (d / "run.log").read_text(errors="ignore").splitlines():
        if l.startswith("NSB "):
            f = l.split(); y, m = int(f[1]), int(f[2])
            if y < NY: k = y * 12 + m; up1[k] = float(f[10]); up2[k] = float(f[11]); gu6[k] = (int(f[3]) >> IP) & 1
    return up1, up2, gu6
def norg6(d):
    u = {}
    for l in (d / "run.log").read_text(errors="ignore").splitlines():
        if l.startswith("NORG y=") and " ip=6 " in l:
            f = dict(t.split("=") for t in l.split()[1:]); u[int(f["y"]) - 1] = float(f["uptake"])
    return u
O = {"c2n_demand": c2n, "cfall": CFALL, "nfall": NFALL, "years": [Y0, Y1 - 1]}
for k, name in (("A", "N2_T_VRN_A"), ("B", "N2_T_VRN_B")):
    d = S2 / name; C, N, P, R = (mon(d, v) for v in ("VEGC", "VEGNSTR", "NPP", "NRESORB"))
    C0, N0 = np.r_[np.nan, C[:-1]], np.r_[np.nan, N[:-1]]
    L = CFALL * N0; G = np.maximum(P, 0) / c2n; Rl = R if k == "B" else np.zeros_like(R)
    X = (N - N0) - (G - L - Rl)
    LC = P - (C - C0); LCe = CFALL * C0                 # implied vs parameter litter C
    rm_noN = np.where(P < 0, -P * N0 / C0, 0.0)          # N that a C:N-preserving loss would have taken (A keeps it)
    up1, up2, gu6 = nsb(d); cut_all = up1 - up2
    sl = slice(Y0 * 12, Y1 * 12); yr = lambda a: np.nansum(a[sl]) / 50
    cyc = lambda a: np.nanmean(a[sl].reshape(50, 12), 0).tolist()
    UST = raw(d, "NUPTAKEST")[0][:NY, 0, IP]; ULAB = raw(d, "NUPTAKELAB")[0][:NY, IP]; UORG = raw(d, "NUPTAKEORG")[0][:NY, IP]
    INNPP = raw(d, "INNPP")[0][:NY, IP]; GPP = raw(d, "GPP")[0][:NY, IP]; nu = norg6(d)
    Cd, Nd = C.reshape(NY, 12)[:, 11], N.reshape(NY, 12)[:, 11]
    o = {"C": float(np.mean(Cd[Y0:Y1])), "N": float(np.mean(Nd[Y0:Y1])), "CN": float(np.mean(Cd[Y0:Y1]) / np.mean(Nd[Y0:Y1])),
         "NPP": yr(P), "NPP_neg": yr(np.minimum(P, 0)), "NPP_pos": yr(np.maximum(P, 0)), "n_neg_months": float(np.mean((P[sl] < 0).reshape(50, 12).sum(1))),
         "INNPP": float(np.mean(INNPP[Y0:Y1])), "GPP": float(np.mean(GPP[Y0:Y1])), "growthN_demand": yr(G), "litterN": yr(L), "release": yr(Rl),
         "rm_noN_equiv": yr(rm_noN), "residual_X": yr(X), "residual_X_neg": yr(np.minimum(X, 0)), "residual_X_pos": yr(np.maximum(X, 0)),
         "litterC_implied": yr(LC), "litterC_param": yr(LCe), "uptake_st": float(np.mean(UST[Y0:Y1])), "uptake_lab": float(np.mean(ULAB[Y0:Y1])),
         "uptake_org": float(np.mean(UORG[Y0:Y1])), "norg_log_uptake": float(np.mean([nu[y] for y in range(Y0, Y1) if y in nu])),
         "cut_all_pfts": yr(cut_all), "giveup_months6": float(gu6[sl].sum()),
         "monthly": {"C": cyc(C), "N": cyc(N), "NPP": cyc(P), "R": cyc(Rl), "X": cyc(X), "G": cyc(G), "L": cyc(L), "rm_noN": cyc(rm_noN), "cut_all": cyc(cut_all),
                     "CN": (np.array(cyc(C)) / np.array(cyc(N))).tolist()}}
    # steady-state check: C:N implied by the yearly fluxes, (NPP_pos - litter C ... ) -> N gain G, losses L + R - X
    O[k] = o
    print(f"\n{k}: C {o['C']:.2f} N {o['N']:.4f} C:N {o['CN']:.2f} (/dem {o['CN']/c2n:.3f})  NPP {o['NPP']:.2f} (+{o['NPP_pos']:.2f} / {o['NPP_neg']:.2f}, {o['n_neg_months']:.1f} neg months)  INNPP {o['INNPP']:.2f} GPP {o['GPP']:.2f}")
    print(f"   N/yr: growth@demand {o['growthN_demand']:.4f}  litter {o['litterN']:.4f}  release {o['release']:.4f}  residual X {o['residual_X']:+.4f} (neg {o['residual_X_neg']:.4f}, pos {o['residual_X_pos']:.4f})  rm C loss w/o N (A keeps) {o['rm_noN_equiv']:.4f}")
    print(f"   litter C implied {o['litterC_implied']:.3f} vs cfall*C {o['litterC_param']:.3f}; uptake st {o['uptake_st']:.4f} lab {o['uptake_lab']:.4f} org {o['uptake_org']:.4f} (NORG log {o['norg_log_uptake']:.4f}); all-PFT cut {o['cut_all_pfts']:.4f}; giveups {o['giveup_months6']}")
    for nm in ("NPP", "G", "L", "R", "X", "rm_noN", "cut_all", "CN"): print(f"   {nm:7s}", " ".join(f"{v:8.4f}" for v in o["monthly"][nm]))
json.dump(O, open(T / "dataN2/an51.json", "w"), indent=1); print("wrote an51.json")
