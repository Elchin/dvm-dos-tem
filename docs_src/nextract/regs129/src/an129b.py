# §129b: per-arm table from fresh pr100+eq100 diagnostic runs (N2_T_R129_*): first mineral layer N and C:N at eq start (restart-pr) and end (restart-eq), N3 (first three mineral) history and loss rates, deeper mineral N, NPP (eq y51-100 mean) and SOC change vs control, ALD. Read-only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
def rr(p):
    d = nc.Dataset(p); q = lambda v: np.array(np.ma.filled(d[v][:].astype(float), np.nan), float)[0, 0]
    C = q("rawc") + q("soma") + q("sompr") + q("somcr"); N = q("orgn"); T = np.nan_to_num(q("TYPEsoil"), nan=-1); Z = q("DZsoil"); n = int((T >= 0).sum())
    return C[:n], N[:n], T[:n], Z[:n]
def yearly(o, v):
    d = nc.Dataset(o / f"{v}_yearly_eq.nc"); return np.array(np.ma.filled(d[v][:].astype(float), np.nan), float)
def stats(tag, base):
    o = S / f"N2_T_R129_{tag}" / "output"; r = {"tag": tag}
    for st, f in (("start", "restart-pr.nc"), ("end", "restart-eq.nc")):
        C, N, T, Z = rr(o / f); mi = [i for i in range(len(T)) if T[i] == 3]; og = [i for i in range(len(T)) if 0 < T[i] <= 2]
        r[st] = dict(first_N=float(N[mi[0]]), first_C=float(C[mi[0]]), first_CN=float(C[mi[0]] / N[mi[0]]), N3=float(N[mi[:3]].sum()), C3=float(C[mi[:3]].sum()), L5_CN=float(C[mi[1]] / N[mi[1]]), L6_CN=float(C[mi[2]] / N[mi[2]]),
                     deep_N=float(N[mi[3:]].sum()), min_C=float(C[mi].sum()), min_N=float(N[mi].sum()), org_C=float(C[og].sum()), org_N=float(N[og].sum()), SOC=float(C.sum()), ntot=float(N.sum()), nlay=len(T), first_top=float(Z[:mi[0]].sum()))
    Nn = yearly(o, "ORGN")[:, :, 0, 0]; T = np.nan_to_num(yearly(o, "LAYERTYPE")[:, :, 0, 0], nan=-1); ny = Nn.shape[0]
    n3 = np.array([Nn[t, [i for i in range(Nn.shape[1]) if T[t, i] == 3][:3]].sum() for t in range(ny)]); n1 = np.array([Nn[t, [i for i in range(Nn.shape[1]) if T[t, i] == 3][0]] for t in range(ny)])
    Cy = sum(np.array(np.ma.filled(nc.Dataset(o / f"{v}_yearly_eq.nc")[v][:].astype(float), np.nan), float)[:, :, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMCR", "SOMPR"))
    def lay(t, k):
        i = [j for j in range(Nn.shape[1]) if T[t, j] == 3][k]; return float(Cy[t, i]), float(Nn[t, i])
    r["yearly"] = {}
    for y in (1, 50, 100):
        r["yearly"][y] = {nm: dict(C=lay(y - 1, k)[0], N=lay(y - 1, k)[1], CN=lay(y - 1, k)[0] / lay(y - 1, k)[1]) for k, nm in enumerate(("L4", "L5", "L6"))}
    r["totN_y1"] = float(np.nansum(Nn[0][T[0] >= 0])); r["totN_y100"] = float(np.nansum(Nn[99][T[99] >= 0])); r["remap_step"] = r["totN_y1"] - r["end"]["ntot"] + (r["end"]["ntot"] - r["start"]["ntot"]) if False else r["totN_y1"] - r["start"]["ntot"]
    r["deepN_y1"] = float(np.nansum(Nn[0][[j for j in range(Nn.shape[1]) if T[0, j] == 3][3:]])); r["deepN_y100"] = float(np.nansum(Nn[99][[j for j in range(Nn.shape[1]) if T[99, j] == 3][3:]]))
    r["N3"] = {y: float(n3[y - 1]) for y in (1, 25, 50, 75, 100)}; r["rate_1_50"] = float((n3[0] - n3[49]) / 49); r["rate_50_100"] = float((n3[49] - n3[99]) / 50); r["rate_1_100"] = float((n3[0] - n3[99]) / 99)
    r["L4_N"] = {y: float(n1[y - 1]) for y in (1, 50, 100)}; r["L4_rate_1_100"] = float((n1[0] - n1[99]) / 99)
    d = nc.Dataset(o / "NPP_monthly_eq.nc"); q = np.array(np.ma.filled(d["NPP"][:].astype(float), np.nan), float)[..., 0, 0]; q[q < -9000] = np.nan
    mm = np.nansum(q.reshape(q.shape[0], -1), axis=1); npp_y = mm.reshape(-1, 12).sum(axis=1)
    r["NPP_51_100"] = float(np.nanmean(npp_y[50:100])); r["NPP_1_10"] = float(np.nanmean(npp_y[:10]))
    try: r["ALD_mean"] = float(np.nanmean(np.where(yearly(o, "ALD") < -9000, np.nan, yearly(o, "ALD")).reshape(-1)[:100]))
    except Exception: r["ALD_mean"] = None
    r["SOC_change"] = r["end"]["SOC"] - r["start"]["SOC"]; r["minC_change"] = r["end"]["min_C"] - r["start"]["min_C"]; r["totN_change"] = r["end"]["ntot"] - r["start"]["ntot"]
    return r
def npp_monthly_check(o):
    d = nc.Dataset(o / "NPP_monthly_eq.nc"); return d["NPP"].shape
tags = sys.argv[2:]; out = {}
print("NPP shape", npp_monthly_check(S / f"N2_T_R129_{tags[0]}" / "output"))
for t in tags: out[t] = stats(t, None)
c = out[tags[0]]
print("arm   | L4 N y1->y100 | L4 C:N y1->y100 | N3 y1->y100 (rate 1-50, 50-100) | L4 rate g/yr (d%) | deeper N y1->y100 | totN step pr->eq y1 | NPP51-100 (d%) | dSOC g (vs ctl) | ALD")
for t in tags:
    r = out[t]; r["NPP_rel"] = r["NPP_51_100"] / c["NPP_51_100"] - 1; r["SOC_rel_vs_ctl"] = r["SOC_change"] - c["SOC_change"]; r["L4_rate_rel"] = r["L4_rate_1_100"] / c["L4_rate_1_100"] - 1
    y1, y3 = r["yearly"][1]["L4"], r["yearly"][100]["L4"]
    print("%-5s | %.1f -> %.1f | %.1f -> %.1f | %.0f -> %.0f (%.3f, %.3f) | %.3f (%+.0f%%) | %.0f -> %.0f | %+.0f | %.1f (%+.1f%%) | %+.0f (%+.0f) | %s" % (t, y1["N"], y3["N"], y1["CN"], y3["CN"], r["N3"][1], r["N3"][100], r["rate_1_50"], r["rate_50_100"], r["L4_rate_1_100"], 100 * r["L4_rate_rel"], r["deepN_y1"], r["deepN_y100"], r["remap_step"], r["NPP_51_100"], 100 * r["NPP_rel"], r["SOC_change"], r["SOC_rel_vs_ctl"], None if r["ALD_mean"] is None else round(r["ALD_mean"], 3)))
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
