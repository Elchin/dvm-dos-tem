# §130b: (a) DON drainage-zone factor if L4-L6 are raised to C:N 21 (RI chain, y300 layers); (b) constant return rate s (g N/yr to L4) that keeps L4 C:N in 19-23, using R79_IA's L4 N and C paths as the un-supplied loss; (c) source stock table. Existing output only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
def rd(s, v):
    a = np.ma.filled(nc.Dataset(S / s / "output" / f"{v}_yearly_eq.nc")[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan; return a[..., 0, 0]
out = {}
# (a) DON zone
ss = ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"]
C = np.concatenate([sum(np.nan_to_num(rd(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in ss]); N = np.concatenate([rd(s, "ORGN") for s in ss]); Z = np.concatenate([rd(s, "LAYERDZ") for s in ss]); T = np.nan_to_num(np.concatenate([rd(s, "LAYERTYPE") for s in ss]), nan=-1)
ALD = np.concatenate([rd(s, "ALD") for s in ss]); DON = np.concatenate([rd(s, "DONLOST").reshape(-1, 1) for s in ss])[:, 0]
t = 295; n = N[t - 5:t + 5].mean(axis=0); dz = np.nanmean(Z[t - 5:t + 5], axis=0); top = np.concatenate([[0], np.nancumsum(np.nan_to_num(dz))[:-1]]); ald = float(np.nanmean(ALD[t - 5:t + 5])); don = float(np.nanmean(DON[t - 5:t + 5]))
def zone(nv, dr):
    s = 0.0
    for i in range(len(nv)):
        if T[t, i] < 0 or np.isnan(nv[i]): continue
        f = 1.0 if top[i] + dz[i] <= dr else ((dr - top[i]) / dz[i] if top[i] < dr else 0.0); s += max(0.0, nv[i]) * f
    return s
Cm = C[t - 5:t + 5].mean(axis=0); res = {"ALD": ald, "DON_y291_300": don}
for tgt in (21, 23, 19):
    n2 = n.copy()
    for i in (4, 5, 6): n2[i] = Cm[i] / tgt
    for dr in (0.70, 0.75):
        res[f"zone_now_dr{dr}"] = zone(n, dr); res[f"zone_t{tgt}_dr{dr}"] = zone(n2, dr); res[f"DONfactor_t{tgt}_dr{dr}"] = zone(n2, dr) / zone(n, dr)
res["DON_pred_t21"] = don * res["DONfactor_t21_dr0.7"]; res["k_don_per_yr"] = don / res["zone_now_dr0.7"]
res["top"] = [round(float(x), 3) for x in top[:10]]; res["N_layers_y300"] = [round(float(x), 1) for x in n[:10]]; out["don"] = res; print("DON:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res.items()})
# (b) hold rate
ia = "N2_T_R79_IA"; Cy = sum(np.nan_to_num(rd(ia, v)) for v in ("SOMRAWC", "SOMA", "SOMCR", "SOMPR")); Ny = rd(ia, "ORGN"); Ty = np.nan_to_num(rd(ia, "LAYERTYPE"), nan=-1)
fi = [[i for i in range(Ny.shape[1]) if Ty[y, i] == 3][0] for y in range(Ny.shape[0])]; Cl = np.array([Cy[y, fi[y]] for y in range(len(fi))]); Nl = np.array([Ny[y, fi[y]] for y in range(len(fi))])
loss = Nl[0] - Nl  # cumulative unsupplied loss path (g), no DON in R79_IA
rates = {"y1_100": (Nl[0] - Nl[99]) / 99, "y100_300": (Nl[99] - Nl[299]) / 200, "y300_500": (Nl[299] - Nl[499]) / 200, "y500_1000": (Nl[499] - Nl[999]) / 500}; print("R79_IA L4 net loss g/yr", {k: round(v, 3) for k, v in rates.items()}); out["R79_IA_L4_loss"] = rates
kd = res["k_don_per_yr"]; hold = {}
for start in (19, 20, 21, 22, 23):
    for cmode in ("C_R79", "C_const"):
        for don_on in (False, True):
            best = []
            for s in np.arange(0.0, 0.45, 0.005):
                N0 = Cl[0] / start; Nn = np.zeros(1000); Nn[0] = N0
                for y in range(1, 1000):
                    d = -(Nl[y - 1] - Nl[y]) + s - (kd * Nn[y - 1] if don_on else 0.0); Nn[y] = Nn[y - 1] + d
                Ccur = Cl[:1000] if cmode == "C_R79" else np.full(1000, Cl[0]); cn = Ccur / Nn
                out_i = np.where((cn > 23) | (cn < 19))[0]; ex = int(out_i[0]) + 1 if len(out_i) else 1000
                best.append((float(s), ex, float(cn[299]), float(cn[-1])))
            ok300 = [b[0] for b in best if b[1] >= 300]; ok1000 = [b[0] for b in best if b[1] >= 1000]
            hold[f"start{start}_{cmode}_{'DON' if don_on else 'noDON'}"] = dict(s_range_300=[min(ok300), max(ok300)] if ok300 else None, s_range_1000=[min(ok1000), max(ok1000)] if ok1000 else None, exit_s0=best[0][1])
out["hold"] = hold
for k, v in hold.items():
    if k.startswith("start21") or k.startswith("start19"): print(k, v)
# (c) stock table
r = json.load(open(H / "tem-dev/hg_t2/regr130/an130a.json"))
out["stocks"] = dict(deep_mineral_N=r["RI"]["deep_y300"]["N"], deep_CN=r["RI"]["deep_y300"]["CN"], org_N_y1=r["RI"]["org_L1_3_y1"]["N"], org_N_y300=r["RI"]["org_L1_3_y300"]["N"], org_spare_79_y1=r["RI"]["org_L1_3_y1"]["spare_N_to_79"], org_spare_79_y300=r["RI"]["org_L1_3_y300"]["spare_N_to_79"],
                     canopy_N_est=(r["C0_uptake_y51_100"]["leaf"] + r["C0_uptake_y51_100"]["stem"]) / (r["C0_uptake_y51_100"]["leaf"] + r["C0_uptake_y51_100"]["stem"] + r["C0_uptake_y51_100"]["root"]))
print(json.dumps(out["stocks"], default=float))
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
