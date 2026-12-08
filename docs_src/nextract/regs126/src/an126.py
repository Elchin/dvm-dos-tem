# §126: per-layer (L1-L9) C:N at start and end of the existing cold-start eq runs (F1 2206, P1 3500, INITA 7600, INITM 7600+mode1) + sp; organic AVLN, NPP (existing output; analysis only)
import json, sys, re, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
ARMS = {"F1": "N2_T_RBLD_F1", "P1": "N2_T_INIT_P1", "INITA": "N2_T_INITA_P1", "INITM": "N2_T_INITM_P1"}
SP = {"P1": "N2_T_INIT_P1S", "INITA": "N2_T_INITA_P1S", "INITM": "N2_T_INITM_P1S", "F1": None}
def rd(p, v):
    a = np.ma.filled(nc.Dataset(p)[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan
    return a[..., 0, 0] if a.shape[-2:] == (10, 10) else a
def geo(p):
    d = nc.Dataset(p); t = np.array(d["TYPEsoil"][:]).reshape(-1)[:0] if False else None
    T = np.ma.filled(d["TYPEsoil"][:], -1); Z = np.ma.filled(d["DZsoil"][:], np.nan)
    T = T[..., 0, 0] if T.ndim >= 3 else T; Z = Z[..., 0, 0] if Z.ndim >= 3 else Z
    T = np.array(T).reshape(-1); Z = np.array(Z, float).reshape(-1); Z[Z < 0] = np.nan
    top = np.concatenate([[0], np.nancumsum(np.nan_to_num(Z))[:-1]]); return T, Z, top
out = {}
for arm, s in ARMS.items():
    o = S / s / "output"; st = "eq"
    C = sum(np.nan_to_num(rd(o / f"{v}_yearly_eq.nc", v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); N = rd(o / "ORGN_yearly_eq.nc", "ORGN"); A = rd(o / "AVLN_yearly_eq.nc", "AVLN")
    npp = rd(o / "NPP_yearly_eq.nc", "NPP"); npp = npp.reshape(npp.shape[0], -1); npp = np.nansum(npp, 1)
    Tp, Zp, tp = geo(o / "restart-pr.nc"); Te, Ze, te = geo(o / "restart-eq.nc")
    cn = C / N; ny = C.shape[0]
    r = dict(years=ny, start_types=Tp[:12].tolist(), start_top=np.round(tp[:12], 3).tolist(), end_types=Te[:12].tolist(), end_top=np.round(te[:12], 3).tolist(), end_dz=np.round(Ze[:12], 3).tolist())
    r["cn_y1"] = np.round(cn[0, :10], 1).tolist(); r["cn_y1_10"] = np.round(np.nanmean(cn[0:10, :10], 0), 1).tolist(); r["cn_y100"] = np.round(np.nanmean(cn[95:105, :10], 0), 1).tolist(); r["cn_y500"] = np.round(np.nanmean(cn[495:505, :10], 0), 1).tolist(); r["cn_end"] = np.round(np.nanmean(cn[ny - 10:ny, :10], 0), 1).tolist()
    # depth-matched: mineral (type 3) layers whose midpoint lies in 0.25-0.55 m at eq end
    mid = te + 0.5 * np.nan_to_num(Ze); sel = [i for i in range(len(Te)) if Te[i] == 3 and 0.25 <= mid[i] <= 0.55]
    r["depth_matched_idx_end"] = sel; r["depth_matched_cn_end"] = [round(float(np.nanmean(cn[ny - 10:, i])), 1) for i in sel]
    first_min = [i for i in range(len(Te)) if Te[i] == 3][:3]; r["first3_mineral_idx_end"] = first_min; r["first3_mineral_cn_end"] = [round(float(np.nanmean(cn[ny - 10:, i])), 1) for i in first_min]
    org = [i for i in range(len(Te)) if 0 <= Te[i] <= 2]; r["org_idx_end"] = org
    r["AVLN_org_g_end"] = float(np.nanmean(np.nansum(A[ny - 50:, [i for i in org if i > 0]], 1))); r["AVLN_L0_end"] = float(np.nanmean(A[ny - 50:, 0])); r["AVLN_total_end"] = float(np.nanmean(np.nansum(A[ny - 50:], 1)))
    r["NPP_eq_end"] = float(np.nanmean(npp[ny - 50:])); r["NPP_eq_start"] = float(np.nanmean(npp[1:11]))
    l13 = [1, 2, 3]; r["L1_3_cn_end"] = [round(float(np.nanmean(cn[ny - 10:, i])), 1) for i in l13]; r["L1_3_types_end"] = [int(Te[i]) for i in l13]
    if SP.get(arm):
        q = S / SP[arm] / "output"; Cs = sum(np.nan_to_num(rd(q / f"{v}_yearly_sp.nc", v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); Ns = rd(q / "ORGN_yearly_sp.nc", "ORGN"); As = rd(q / "AVLN_yearly_sp.nc", "AVLN")
        ns = rd(q / "NPP_yearly_sp.nc", "NPP"); ns = np.nansum(ns.reshape(ns.shape[0], -1), 1); m = Cs.shape[0]
        r["sp_years"] = m; r["cn_sp_end"] = np.round(np.nanmean((Cs / Ns)[m - 10:, :10], 0), 1).tolist(); r["NPP_sp_end"] = float(np.nanmean(ns[m - 50:])); r["AVLN_org_g_sp"] = float(np.nanmean(np.nansum(As[m - 50:, [i for i in org if i > 0]], 1))); r["AVLN_L0_sp"] = float(np.nanmean(As[m - 50:, 0]))
    out[arm] = r
    print("=====", arm, s, "eq yrs", ny)
    for k in ("start_types", "start_top", "end_types", "end_top", "cn_y1", "cn_y100", "cn_y500", "cn_end", "first3_mineral_idx_end", "first3_mineral_cn_end", "depth_matched_idx_end", "depth_matched_cn_end", "L1_3_types_end", "L1_3_cn_end", "cn_sp_end"):
        if k in r: print("  %-24s" % k, r[k])
    print("  AVLN org(g, excl moss) eq-end %.4f | moss L0 %.4f | total %.3f | NPP eq start %.1f end %.1f | sp: NPP %s AVLN org %s L0 %s" % (r["AVLN_org_g_end"], r["AVLN_L0_end"], r["AVLN_total_end"], r["NPP_eq_start"], r["NPP_eq_end"], r.get("NPP_sp_end"), r.get("AVLN_org_g_sp"), r.get("AVLN_L0_sp")))
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
