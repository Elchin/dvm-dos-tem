# §128c: attribution table from existing builds (an128a/an128b output) + C3/N3 aggregates from restarts; RI claim check; extrapolated low-start numbers. Read-only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"; D = H / "tem-dev/hg_t2"
A = {r["site"]: r for r in json.load(open(D / "regr128/an128a.json"))}; B = {r["site"]: r for r in json.load(open(D / "regr128/an128b.json")) if "N3" in r}
def rs(p):
    d = nc.Dataset(p); g = lambda v: np.array(np.ma.filled(d[v][:].astype(float), np.nan), float)[0, 0]
    C = g("rawc") + g("soma") + g("sompr") + g("somcr"); N = g("orgn"); T = np.nan_to_num(g("TYPEsoil"), nan=-1); n = int((T >= 0).sum()); mi = [i for i in range(n) if T[i] == 3]
    return C, N, mi
out = {}
rows = [("F1", "N2_T_RBLD_F1"), ("INITA_P1", "N2_T_INITA_P1"), ("R78_FA", "N2_T_R78_FA"), ("R86_M_A", "N2_T_R86_M_A"), ("R89_C_K", "N2_T_R89_C_K"), ("R88_CS11", "N2_T_R88_B_CS11"), ("R85_E_A", "N2_T_R85_E_A"),
        ("DIAG_B6", "N2_T_DIAG_B6"), ("R79_BA", "N2_T_R79_BA"), ("R79_IA", "N2_T_R79_IA"), ("TC_b4f1_A", "TC_b4f1_A"), ("TC_ctl_A", "TC_ctl_A")]
for tag, s in rows:
    r = A[s]; res = {}
    for st in ("pr", "eq"):
        C, N, mi = rs(S / s / f"output/restart-{st}.nc"); c3 = float(np.nansum(C[mi[:3]])); n3 = float(np.nansum(N[mi[:3]]))
        res[st] = dict(first_C=float(C[mi[0]]), first_N=float(N[mi[0]]), first_CN=float(C[mi[0]] / N[mi[0]]), C3=c3, N3=n3, CN3=c3 / n3, Ndeep=float(np.nansum(N[mi[3:]])), Cdeep=float(np.nansum(C[mi[3:]])))
    res["cfg"] = dict(mode=r["mode"], don=r["don"], sol=r["sol"], eq=r["eqyrs"], bnf=r["bnf"], norg=r["norg"])
    out[tag] = res
    print("%-10s m%s d%s eq%s bnf%s | first mineral N %.1f->%.1f  C:N %.1f->%.1f | N3 %.0f->%.0f  C3 %.0f->%.0f  CN3 %.1f->%.1f | deeper N %.0f->%.0f" % (tag, r["mode"], r["don"], r["eqyrs"], r["bnf"][1], res["pr"]["first_N"], res["eq"]["first_N"], res["pr"]["first_CN"], res["eq"]["first_CN"], res["pr"]["N3"], res["eq"]["N3"], res["pr"]["C3"], res["eq"]["C3"], res["pr"]["CN3"], res["eq"]["CN3"], res["pr"]["Ndeep"], res["eq"]["Ndeep"]))
# K minus M_A and FA at the same eq year; bracket for K aggregate CN3 at y1000 (C3 between K end and M_A end)
K, M, F = B["N2_T_R89_C_K"]["N3"], B["N2_T_R86_M_A"]["N3"], B["N2_T_R78_FA"]["N3"]
diffs = {y: dict(K=K[y], M=M[y], FA=F[y], K_minus_M=round(K[y] - M[y], 1), FA_minus_M=round(F[y] - M[y], 1)) for y in M if y in K}
out["N3_compare"] = diffs; print(diffs)
c3K, c3M = out["R89_C_K"]["eq"]["C3"], out["R86_M_A"]["eq"]["C3"]; out["K_y1000_CN3_bracket"] = [c3K / K["1000"], c3M / K["1000"]]; print("K y1000 CN3 bracket %.0f-%.0f; K y2000 %.0f; M_A y1000 %.0f; FA %.0f; F1 %.0f" % (c3K / K["1000"], c3M / K["1000"], out["R89_C_K"]["eq"]["CN3"], out["R86_M_A"]["eq"]["CN3"], out["R78_FA"]["eq"]["CN3"], out["F1"]["eq"]["CN3"]))
# loss rates g N/yr in first three mineral layers
for s in ("N2_T_R79_IA", "N2_T_R89_C_K", "N2_T_R86_M_A", "N2_T_R78_FA"):
    n3 = B[s]["N3"]; ys = sorted(n3, key=int); rates = {f"{a}-{b}": round((n3[a] - n3[b]) / (int(b) - int(a)), 3) for a, b in zip(ys[:-1], ys[1:])}
    out["rates_" + s] = rates; print(s, "N3 loss g/yr:", rates)
# extrapolation for a low start (R79_IA analogue): N3 for start CN 21, exit time from 21 to 23, and start needed to land at 21/19 after eq1000
C3s = out["R79_IA"]["pr"]["C3"]; ra = out["rates_N2_T_R79_IA"]
n3_21 = C3s / 21; need = {"CN_start_21": {"N3": n3_21, "N_to_23": C3s / 23, "loss_to_exit": n3_21 - C3s / 23, "yrs_at_046": (n3_21 - C3s / 23) / 0.46, "yrs_at_036": (n3_21 - C3s / 23) / 0.36, "yrs_at_030": (n3_21 - C3s / 23) / 0.30}}
loss1000 = B["N2_T_R79_IA"]["N3"]["1"] - B["N2_T_R79_IA"]["N3"]["1000"]; C3e = out["R79_IA"]["eq"]["C3"]
for tgt in (21, 19, 23):
    n3_end = C3e / tgt; n3_start = n3_end + loss1000; need[f"land_{tgt}_after_eq1000"] = dict(N3_end=n3_end, N3_start=n3_start, CN3_start=C3s / n3_start)
out["low_start_extrap"] = need; print(json.dumps(need, indent=1, default=float)); print("R79_IA N3 loss over 1000 y %.0f g; C3 eq %.0f vs start %.0f" % (loss1000, C3e, C3s))
# RI claim from an125b
d = json.load(open(H / "tem-dev/nextract/wt/docs_src/nextract/regs125/data/an125b.json"))["RI"]["idx4"]; out["RI_L4"] = {k: d[k] for k in ("cn_y1", "cn_y100", "cn_y200", "cn_y300", "dN_per_yr", "dC_per_yr")}; print("RI L4", out["RI_L4"])
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
