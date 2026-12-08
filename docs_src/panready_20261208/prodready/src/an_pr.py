#!/usr/bin/env python3
"""Production-readiness checks on runs/PR (binHD = this commit, repo parameters): scores, NaN scan, bit-identity vs earlier
binPR1 runs on the equivalent parameter copies, Hg-on hg_t2-default identities. Writes OUT/data/*.json|md and a figure."""
import sys, json, re, glob
from pathlib import Path
OUTA = sys.argv[1]; sys.argv = [sys.argv[0], OUTA]
exec((Path.home() / "tem-dev/panarctic_ready/an_item1.py").read_text().split("S = {r: score(r)")[0])
O = Path(OUTA); RR = R
def ncvars(d):
    out = {}
    for f in sorted(glob.glob(str(d / "*.nc"))):
        n = Path(f).name
        if n.startswith("restart") or n == "run_status.nc": pass
        with nc.Dataset(f) as ds:
            for k, v in ds.variables.items():
                a = v[:]; out[(n, k)] = np.ma.filled(a.astype(float), np.nan) if v.dtype.kind in "fiu" else None
    return out
def csvs(d): return {Path(f).name: Path(f).read_bytes() for f in glob.glob(str(d / "*.csv"))}
def ident(a, b):
    A, B = ncvars(RR / a / "output"), ncvars(RR / b / "output"); diff = []
    for k in sorted(set(A) | set(B)):
        if k not in A or k not in B: diff.append(f"{k} missing in {'A' if k not in A else 'B'}"); continue
        x, y = A[k], B[k]
        if x is None or y is None: continue
        if k == ("run_status.nc", "total_runtime"): continue   # wall-clock seconds, not model output
        if x.shape != y.shape or not np.array_equal(x, y, equal_nan=True): diff.append(str(k))
    ca, cb = csvs(RR / a / "output"), csvs(RR / b / "output")
    for k in sorted(set(ca) | set(cb)):
        if ca.get(k) != cb.get(k): diff.append("csv:" + k)
    return dict(n_nc_vars=len(A), n_csv=len(ca), n_diff=len(diff), diff=diff[:12])
def nans(run):
    n = 0
    for f in glob.glob(str(RR / run / "output/*.nc")):
        with nc.Dataset(f) as ds:
            for k, v in ds.variables.items():
                if v.dtype.kind == "f": n += int(np.isnan(np.ma.filled(v[:].astype(float), 0.0)).sum())
    return n
PCN = {6: 24.56, 55: 24.56, 31: 22.81, 61: 22.81, 75: 20.26, 92: 21.81, 93: 29.17, 5: 24.41, 13: 26.19, 50: 26.63}
S = {}
for d in sorted((RR / "PR").glob("*_repo")):
    nm = "PR/" + d.name; c = int(d.name[1:3]); log = (d / "run.log").read_text(); s = {"cmt": c, "tmpl": d.name[0]}
    s["exit"] = re.findall(r"EXIT_CODE=(\d+)", log)[-1]; s["linecount_fatal"] = "expected 18 or 35 or 41" in log
    try:
        s.update(score(nm)); av = np.array(s["_series"]["AVLN"]); s["AVLN_max_jump"] = float(np.nanmax(np.diff(av))); s["AVLN_max_jump_year"] = int(np.nanargmax(np.diff(av)) + 1)
        so = v(nm, "SOC")[-1]; on = v(nm, "ORGN")[-1]; ok = (on > 0) & np.isfinite(so); cnl = np.where(ok, so / np.where(on > 0, on, 1), np.inf)
        s["stranded"] = float(np.nansum(on[ok & (cnl < 5)])); s["nan_values"] = nans(nm); s["completed"] = s["exit"] == "0" and s["years"] == 65
        s["y0_match"] = abs(s["y0_cn_min"] - PCN[c]) < 0.01 and abs(s["y0_cn_max"] - PCN[c]) < 0.01
    except Exception as e: s["error"] = repr(e)[:200]; s["completed"] = False
    S[d.name] = s
PAIR = {"T06_repo": "AC/T06A", "T55_repo": "AC/T55A", "T31_repo": "AC/T31A", "W31_repo": "AC/W31A", "W61_repo": "AC/W61A",
        "T75_repo": "DK2/T75K", "T92_repo": "DK2/T92K", "T93_repo": "DK2/T93K", "W75_repo": "DK2/W75K", "W92_repo": "DK2/W92K", "W93_repo": "DK2/W93K",
        "T05_repo": "AC/T05A", "T13_repo": "AC/T13A", "T50_repo": "AC/T50A"}
for k, p in PAIR.items(): S[k]["ident_vs"] = p; S[k]["ident"] = ident("PR/" + k, p)
HG = {}
for a, b, expect in (("PR/HG_absent_HD", "PR/HG_t2eq1_HD", "identical (absent hg_t2 = explicit 1)"),
                     ("PR/HG_t2eq0_HD", "PR/HG_t2eq0_PR1", "identical (T1 path unchanged by this commit)"),
                     ("PR/HG_absent_PR1", "PR/HG_t2eq0_PR1", "identical (old default = T1)"),
                     ("PR/HG_absent_HD", "PR/HG_t2eq0_HD", "different (new default T2 vs T1)")):
    ex = [re.findall(r"EXIT_CODE=(\d+)", (RR / r / "run.log").read_text())[-1] for r in (a, b)]
    HG[f"{a} vs {b}"] = dict(expect=expect, exits=ex, **ident(a, b))
hgfiles = sorted(Path(f).name for f in glob.glob(str(RR / "PR/HG_absent_HD/output/*")) if "hg" in Path(f).name.lower() or "Hg" in Path(f).name)
json.dump(dict(runs=S, hg=HG, hg_files=hgfiles), open(O / "data/prodready_checks.json", "w"), indent=1, default=float)
g = lambda x, f="%.3g": "-" if x is None else f % x
L = ["| run | CMT | template | exit | line-count FATAL | year-0 C:N | expected | NaN | AVLN end | unrooted | max 1-yr AVLN rise (yr) | stranded ORGN | humic C:N | NPP last10 | bit-identical to | differing vars |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for k, s in S.items():
    if "error" in s: L.append(f"| {k} | {s['cmt']:02d} | {s['tmpl']} | {s['exit']} | {s['linecount_fatal']} | ERROR {s['error'][:60]} |" + " - |" * 10); continue
    a = s["AVLN_split_last"]
    L.append(f"| {k} | {s['cmt']:02d} | {s['tmpl']} | {s['exit']} | {s['linecount_fatal']} | {s['y0_cn_min']:.2f} | {PCN[s['cmt']]} | {s['nan_values']} | {g(a['total'])} | {g(a['unrooted'])} | {g(s['AVLN_max_jump'])} ({s['AVLN_max_jump_year']}) | {g(s['stranded'], '%.0f')} | {g(s['CN_last_year']['humic'])} | {g(s['NPP_last10'])} | {s['ident_vs']} | {s['ident']['n_diff']} of {s['ident']['n_nc_vars']} |")
L += ["", "| Hg-on comparison | expected | exits | nc vars | csv files | differing |", "|---|---|---|---|---|---|"]
for k, h in HG.items(): L.append(f"| {k} | {h['expect']} | {'/'.join(h['exits'])} | {h['n_nc_vars']} | {h['n_csv']} | {h['n_diff']} {('(' + ', '.join(h['diff'][:4]) + ')') if h['n_diff'] else ''} |")
(O / "data/prodready_checks.md").write_text("\n".join(L) + "\n"); print("\n".join(L)); print("HG files:", hgfiles[:20])
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
ks = list(S); x = np.arange(len(ks))
ax[0].bar(x - 0.2, [PCN[S[k]["cmt"]] for k in ks], 0.4, color="#1a7", label="repo parameters/cmt_bgcsoil.txt")
ax[0].bar(x + 0.2, [S[k].get("y0_cn_min", 0) for k in ks], 0.4, color="#333", label="model year 0 (binHD)")
ax[0].set_xticks(x); ax[0].set_xticklabels([k.replace("_repo", "") for k in ks], rotation=60, fontsize=8); ax[0].set_ylabel("start C:N"); ax[0].legend(fontsize=8)
ax[0].set_title("start C:N on the committed parameters (T = Toolik, W = bog template)")
for k in ks:
    s = S[k]
    if s.get("completed"): ax[1].plot(np.maximum(s["_series"]["AVLN"], 1e-3), lw=2 if s["cmt"] in (6, 55) else 0.9, color="#d33" if s["cmt"] in (6, 55) else ("#17a" if s["tmpl"] == "W" else "#7a7"), label=k.replace("_repo", "") if s["cmt"] in (6, 55, 75, 92, 93) else None)
ax[1].set_yscale("log"); ax[1].set_xlabel("eq year (after pr10)"); ax[1].set_ylabel("column AVLN (g N m-2)"); ax[1].legend(fontsize=7, ncol=2)
ax[1].set_title("default legacy layer remap: CMT06/55 Toolik release (red), others no spike")
fig.suptitle("PRODREADY fig 1: committed parameters, binHD (this commit), fresh pr10+eq65 (NOT equilibrium)"); fig.tight_layout()
fig.savefig(O / "figures/prodready_fig1_params_avln.png", dpi=105)
