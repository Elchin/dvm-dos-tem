#!/usr/bin/env python3
"""Score DK2 runs (CMT75/92/93 on dedupKEEP2 copy) and compare with the earlier dedupTEST runs (AC/*_DD*, FIRST blocks kept). Load test only."""
import sys, json, re, glob
from pathlib import Path
OUTA = sys.argv[1]; sys.argv = [sys.argv[0], OUTA]
exec((Path.home() / "tem-dev/panarctic_ready/an_item1.py").read_text().split("S = {r: score(r)")[0])
P2 = Path.home() / "tem-dev/panarctic_ready"; AC = json.load(open(P2 / "allcmt/out3/data/allcmt_scores.json"))
PCN = {75: 20.26, 92: 21.81, 93: 29.17}; S = {}
def nans(run):
    n = 0; files = 0
    for f in glob.glob(str(R / run / "output/*.nc")):
        d = nc.Dataset(f)
        for k, var in d.variables.items():
            if var.dtype.kind != "f" or var.ndim < 1: continue
            a = var[:]; files += 1; n += int(np.isnan(np.ma.filled(a.astype(float), 0.0)).sum())
    return n, files
for d in sorted((R / "DK2").iterdir()):
    nm = "DK2/" + d.name; c = int(d.name[1:3]); s = {"cmt": c, "tmpl": d.name[0], "lf": d.name.endswith("_LF")}
    log = (d / "run.log").read_text(); s["exit"] = re.findall(r"EXIT_CODE=(\d+)", log)[-1]; s["linecount_fatal"] = "expected 18 or 35 or 41" in log
    s["param_cn"] = PCN[c]
    try:
        s.update(score(nm)); av = np.array(s["_series"]["AVLN"]); s["AVLN_max_jump"] = float(np.nanmax(np.diff(av)))
        so = v(nm, "SOC")[-1]; on = v(nm, "ORGN")[-1]; ok = (on > 0) & np.isfinite(so); cnl = np.where(ok, so / np.where(on > 0, on, 1), np.inf)
        s["stranded"] = float(np.nansum(on[ok & (cnl < 5)])); s["y0_match"] = abs(s["y0_cn_min"] - PCN[c]) < 0.005 * PCN[c] and abs(s["y0_cn_max"] - PCN[c]) < 0.005 * PCN[c]
        s["nan_values"], s["nc_files_checked"] = nans(nm); s["completed"] = s["exit"] == "0" and s["years"] == 65
    except Exception as e: s["error"] = repr(e)[:200]; s["completed"] = False
    pr = AC.get(f"{d.name[0]}{c}A_DD" + ("_LF" if s["lf"] else "")); s["prev_dedupTEST"] = None if not pr else dict({k: pr.get(k) for k in ("NPP_last10", "stranded_ORGN_lowCN", "AVLN_max_jump")}, **{"AVLN_end": pr["AVLN_split_last"]["total"], "GPP_last10": pr["GPP_last10"], "humic": pr["CN_last_year"]["humic"], "first_mineral": pr["CN_last_year"]["first_mineral"]})
    S[d.name] = s
json.dump(S, open(Path(OUTA) / "data/dk2_scores.json", "w"), indent=1, default=float)
g = lambda x, f="%.3g": "-" if x is None else f % x
H = "| run | tmpl | layer fix | exit | yrs | line-count FATAL | param C:N | year-0 C:N | NaN values | AVLN end total | AVLN end unrooted | max 1-yr AVLN rise | stranded ORGN (C:N<5) | humic C:N | 1st mineral C:N | GPP last10 | NPP last10 | SOC drift | safety-net | ALD |"
L = [H, "|" + "---|" * (H.count("|") - 1)]
for k, s in S.items():
    if "error" in s: L.append(f"| {k} | {s['tmpl']} | {int(s['lf'])} | {s['exit']} | - | {s['linecount_fatal']} | {s['param_cn']} | ERROR {s['error'][:60]} |" + " - |" * 12); continue
    a = s["AVLN_split_last"]; h = s["CN_last_year"]
    L.append(f"| {k} | {s['tmpl']} | {int(s['lf'])} | {s['exit']} | {s['years']} | {s['linecount_fatal']} | {s['param_cn']} | {s['y0_cn_min']:.2f}{'' if s['y0_match'] else ' MISMATCH'} | {s['nan_values']} | {g(a['total'])} | {g(a['unrooted'])} | {g(s['AVLN_max_jump'])} | {g(s['stranded'], '%.0f')} | {g(h['humic'])} | {g(h['first_mineral'])} | {g(s['GPP_last10'])} | {g(s['NPP_last10'])} | {g(s['SOC_drift'], '%.0f')} | {s['safetynet_events']} | {g(s['ALD_last10'])} |")
(Path(OUTA) / "data/dk2_table.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
C = ["| run | NPP last10 KEEP2 | NPP last10 dedupTEST (first blocks) | GPP KEEP2 / dedupTEST | stranded KEEP2 / dedupTEST | AVLN end KEEP2 / dedupTEST | humic C:N KEEP2 / dedupTEST |", "|---|---|---|---|---|---|---|"]
for k, s in S.items():
    p = s.get("prev_dedupTEST")
    if p and s.get("completed"): C.append(f"| {k} | {g(s['NPP_last10'])} | {g(p['NPP_last10'])} | {g(s['GPP_last10'])} / {g(p['GPP_last10'])} | {g(s['stranded'], '%.0f')} / {g(p['stranded_ORGN_lowCN'], '%.0f')} | {g(s['AVLN_split_last']['total'])} / {g(p['AVLN_end'])} | {g(s['CN_last_year']['humic'])} / {g(p['humic'])} |")
(Path(OUTA) / "data/dk2_vs_dedupTEST.md").write_text("\n".join(C) + "\n"); print("\n".join(C))
fig, ax = plt.subplots(2, 3, figsize=(14, 7))
for j, c in enumerate((75, 92, 93)):
    for i, var in enumerate(("NPP", "AVLN")):
        for t, col in (("T", "#c60"), ("W", "#17a")):
            for lf, ls in ((False, "-"), (True, ":")):
                s = S.get(f"{t}{c}K" + ("_LF" if lf else ""))
                if s and s.get("completed"): ax[i, j].plot(np.maximum(s["_series"][var], 1e-3) if var == "AVLN" else s["_series"][var], color=col, ls=ls, label=f"{'Toolik' if t=='T' else 'bog'}{' +layer fixes' if lf else ''}")
                p = AC.get(f"{t}{c}A_DD" + ("_LF" if lf else ""))
                if p and p.get("completed") and not lf: ax[i, j].plot(np.maximum(p["_series"][var], 1e-3) if var == "AVLN" else p["_series"][var], color=col, ls="--", lw=0.8, alpha=0.6, label=f"{'Toolik' if t=='T' else 'bog'} dedupTEST (1st blocks)")
        ax[i, j].set_title(f"CMT{c} {var}" + (" (g N m-2, log)" if var == "AVLN" else " (g C m-2 yr-1)")); ax[i, j].set_xlabel("eq year (after pr10)")
        if var == "AVLN": ax[i, j].set_yscale("log")
ax[0, 0].legend(fontsize=6); fig.suptitle("DEDUPKEEP2: CMT75/92/93 on production-matching (second) blocks, fresh pr10+eq65 (load test, NOT equilibrium)"); fig.tight_layout()
fig.savefig(Path(OUTA) / "figures/dk2_fig1_cmt75_92_93.png", dpi=105)
print("NOTCOMPLETED", [k for k, s in S.items() if not s["completed"]], "NAN", {k: s["nan_values"] for k, s in S.items() if s.get("nan_values")})
