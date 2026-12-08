# §130a: sizing for a design note on an N return to the rooted mineral. Existing output only (RI/REF chains, section 129 control, R79_IA, CK). Read-only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
def rd(s, v, mon=False):
    f = S / s / "output" / (f"{v}_monthly_eq.nc" if mon else f"{v}_yearly_eq.nc")
    a = np.ma.filled(nc.Dataset(f)[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan; return a[..., 0, 0]
def cat(ss, v, mon=False): return np.concatenate([rd(s, v, mon) for s in ss], axis=0)
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
out = {}
def soil(ss):
    C = sum(np.nan_to_num(cat(ss, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); N = cat(ss, "ORGN"); T = np.nan_to_num(cat(ss, "LAYERTYPE"), nan=-1); Z = cat(ss, "LAYERDZ"); return C, N, T, Z
def w(x, a, b): return float(np.nanmean(x[a:b]))
for arm, ss in CH.items():
    C, N, T, Z = soil(ss); ny = N.shape[0]; r = {"ny": ny}
    r["layers"] = {}
    for k, i in enumerate((4, 5, 6)):
        L = {}
        for y in (1, 100, 200, 300):
            a, b = max(0, y - 6), min(ny, y + 4); L[y] = dict(C=w(C[:, i], a, b), N=w(N[:, i], a, b), CN=w(C[:, i], a, b) / w(N[:, i], a, b))
        L["dN_1_100"] = (L[100]["N"] - L[1]["N"]) / 99; L["dN_200_300"] = (L[300]["N"] - L[200]["N"]) / 100; L["dC_1_100"] = (L[100]["C"] - L[1]["C"]) / 99; L["dC_200_300"] = (L[300]["C"] - L[200]["C"]) / 100
        r["layers"]["L%d" % (k + 4)] = L
    for y in (1, 300):
        a, b = max(0, y - 6), min(ny, y + 4)
        mi = [i for i in range(N.shape[1]) if T[min(y, ny) - 1, i] == 3]; og = [i for i in range(1, 4)]
        r["org_L1_3_y%d" % y] = dict(C=float(np.nansum([w(C[:, i], a, b) for i in og])), N=float(np.nansum([w(N[:, i], a, b) for i in og])))
        r["org_L1_3_y%d" % y]["CN"] = r["org_L1_3_y%d" % y]["C"] / r["org_L1_3_y%d" % y]["N"]; r["org_L1_3_y%d" % y]["spare_N_to_79"] = r["org_L1_3_y%d" % y]["N"] - r["org_L1_3_y%d" % y]["C"] / 79
        r["org_L1_3_y%d" % y]["need_N_to_36"] = r["org_L1_3_y%d" % y]["C"] / 36 - r["org_L1_3_y%d" % y]["N"]
        r["deep_y%d" % y] = dict(N=float(np.nansum([w(N[:, i], a, b) for i in mi[3:]])), C=float(np.nansum([w(C[:, i], a, b) for i in mi[3:]]))); r["deep_y%d" % y]["CN"] = r["deep_y%d" % y]["C"] / r["deep_y%d" % y]["N"]
        r["mineral_all_y%d" % y] = dict(N=float(np.nansum([w(N[:, i], a, b) for i in mi])), C=float(np.nansum([w(C[:, i], a, b) for i in mi])))
        r["colN_y%d" % y] = float(np.nansum([w(N[:, i], a, b) for i in range(N.shape[1]) if T[min(y, ny) - 1, i] >= 0]))
    tgt = {}
    for t in (19, 21, 23):
        for y in (1, 300):
            l4 = r["layers"]["L4"][y]; l46 = [r["layers"]["L%d" % k][y] for k in (4, 5, 6)]
            tgt["N_to_%d_L4_y%d" % (t, y)] = l4["C"] / t - l4["N"]; tgt["N_to_%d_L4to6_y%d" % (t, y)] = sum(x["C"] / t - x["N"] for x in l46)
    r["need"] = tgt
    # DON drainage zone proxy: layers above the ALD (yearly ALD), N in zone now vs with L4-L6 at C:N 21
    ald = np.nanmean(rd(ss[0], "ALD")[:50]) if arm == "RI" else np.nanmean(rd(ss[0], "ALD")[:50]); r["ALD_first50"] = float(ald)
    out[arm] = r
    # uptake and DON
    U = {}
    for tag, rng in (("y1_50", (0, 50)), ("y250_300", (250, 300))):
        a, b = rng; sm = lambda v: np.nansum(cat(ss, v).reshape(cat(ss, v).shape[0], -1), axis=1)
        U[tag] = dict(ST=float(np.nanmean(sm("NUPTAKEST")[a:b])), LAB=float(np.nanmean(sm("NUPTAKELAB")[a:b])), ORG=float(np.nanmean(sm("NUPTAKEORG")[a:b])), DON=float(np.nanmean(sm("DONLOST")[a:b])), NINPUT=float(np.nanmean(sm("NINPUT")[a:b])), NLOST=float(np.nanmean(sm("NLOST")[a:b])))
    r["uptake"] = U; print(arm, "uptake/budget:", json.dumps(U, default=float)[:900])
# control (section 129) uptake split by part (monthly), eq y51-100, and ORGN/NUPTAKE totals
c0 = "N2_T_R129_C0"; st = rd(c0, "NUPTAKEST", True); lab = rd(c0, "NUPTAKELAB", True); org = rd(c0, "NUPTAKEORG")
stp = np.nansum(st, axis=2).reshape(-1, 12, 3).sum(axis=1)  # (year, part)
labY = np.nansum(lab, axis=1).reshape(-1, 12).sum(axis=1); orgY = np.nansum(org, axis=1)
out["C0_uptake_y51_100"] = dict(leaf=float(stp[50:, 0].mean()), stem=float(stp[50:, 1].mean()), root=float(stp[50:, 2].mean()), LAB=float(labY[50:].mean()), ORG=float(orgY[50:].mean()), DON=float(np.nanmean(rd(c0, "DONLOST")[50:])) if (S / c0 / "output/DONLOST_yearly_eq.nc").exists() else None)
print("C0 uptake by part y51-100:", out["C0_uptake_y51_100"])
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for arm in out:
    r = out[arm]; print("==", arm, "ALD", round(r["ALD_first50"], 3), "colN y1 %.0f y300 %.0f" % (r["colN_y1"], r["colN_y300"]))
    for L in ("L4", "L5", "L6"):
        l = r["layers"][L]; print("  ", L, {y: (round(l[y]["C"]), round(l[y]["N"], 1), round(l[y]["CN"], 1)) for y in (1, 100, 200, 300)}, "dN(1-100) %.4f dN(200-300) %.4f dC(1-100) %.2f dC(200-300) %.2f" % (l["dN_1_100"], l["dN_200_300"], l["dC_1_100"], l["dC_200_300"]))
    print("   organic L1-3:", {k: {kk: round(vv, 1) for kk, vv in r[k].items()} for k in ("org_L1_3_y1", "org_L1_3_y300")}); print("   deep mineral:", {k: {kk: round(vv, 1) for kk, vv in r[k].items()} for k in ("deep_y1", "deep_y300")})
    print("   need:", {k: round(v) for k, v in r["need"].items()})
