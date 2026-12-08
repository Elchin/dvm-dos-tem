#!/usr/bin/env python3
"""All-CMT reading-A test scoring (runs/AC). Reuses score() from an_item1.py (Item-1 metrics).
Writes OUT/data/allcmt_{params_table.md,scores.json,table.md}, OUT/figures/allcmt_fig{1,2,3}.png. 65 eq yr after pr10 = NOT equilibrium."""
import sys, json, re, csv
from pathlib import Path
OUTA = sys.argv[1]; sys.argv = [sys.argv[0], OUTA]
code = (Path.home() / "tem-dev/panarctic_ready/an_item1.py").read_text().split("S = {r: score(r)")[0]
exec(code)  # v, rst, runlog, score, np, nc, plt, R, OUT
R = R / "AC"; P2 = Path.home() / "tem-dev/panarctic_ready"; A = P2 / "allcmt"
CHG = [6, 31, 55, 61]; JUMP, STRAND = 50.0, 50.0
# ---------- phase 1: parameter table ----------
rd = lambda f: {int(r["cmt"]): r for r in csv.DictReader(open(f))}
Crep, Ca, Cpre = rd(A / "cn_repo.csv"), rd(A / "cn_readingA.csv"), rd(A / "cn_pre99cb5928.csv")
PT = ["| CMT | name | repo C:N | reading A C:N | pre-99cb5928 C:N | initsoln repo -> A | changed | A matches pre-99cb5928 |", "|---|---|---|---|---|---|---|---|"]
pcheck = {}
for c in sorted(Crep):
    r, a = Crep[c], Ca[c]; p = Cpre.get(c); ch = r["initsoln"] != a["initsoln"]
    m = (abs(float(a["start_cn"]) - float(p["start_cn"])) < 0.01) if p else None
    pcheck[c] = dict(repo=float(r["start_cn"]), A=float(a["start_cn"]), pre=float(p["start_cn"]) if p else None, changed=ch, A_eq_pre=m)
    PT.append(f"| {c:02d} | {r['name'][:28]} | {r['start_cn']} | {a['start_cn']} | {p['start_cn'] if p else 'n/a (CMT added later)'} | {r['initsoln']} -> {a['initsoln']} | {'**yes**' if ch else 'no'} | {'-' if m is None else ('yes' if m else 'no')} |")
(OUT / "data/allcmt_params_table.md").write_text("\n".join(PT) + "\n")
print("PARAM: n_cmt", len(Crep), "changed", [c for c in pcheck if pcheck[c]["changed"]], "changed&match_pre", [c for c in pcheck if pcheck[c]["changed"] and pcheck[c]["A_eq_pre"]])
# ---------- runs ----------
S = {}
for d in sorted(R.iterdir()):
    if not d.is_dir() or not (d / "run.log").exists(): continue
    nm = d.name; c = int(nm[1:3]); tag = nm[3]
    if "_R2" in nm: continue  # handled below
    s = {"cmt": c, "tmpl": nm[0], "params": tag, "lf": nm.endswith("_LF"), "dedup_test": "_DD" in nm}
    log = (d / "run.log").read_text(); ex = re.findall(r"EXIT_CODE=(\d+)", log); s["exit"] = ex[-1] if ex else "none"
    s["param_cn"] = pcheck[c]["A" if tag == "A" else "repo"]
    try:
        s.update(score(nm))
        av = np.array(s["_series"]["AVLN"]); s["AVLN_max"] = float(np.nanmax(av)); s["AVLN_max_year"] = int(np.nanargmax(av))
        dj = np.diff(av); s["AVLN_max_jump"] = float(np.nanmax(dj)); s["AVLN_max_jump_year"] = int(np.nanargmax(dj) + 1)
        so = v(nm, "SOC")[-1]; on = v(nm, "ORGN")[-1]; ok = (on > 0) & np.isfinite(so)
        cnl = np.where(ok, so / np.where(on > 0, on, 1), np.inf); s["stranded_ORGN_lowCN"] = float(np.nansum(on[ok & (cnl < 5)]))
        s["y0_matches_param"] = bool(abs(s["y0_cn_min"] - s["param_cn"]) < 0.005 * s["param_cn"] and abs(s["y0_cn_max"] - s["param_cn"]) < 0.005 * s["param_cn"])
        s["release_spike"] = s["AVLN_max_jump"] > JUMP; s["stranded"] = s["stranded_ORGN_lowCN"] > STRAND
        s["completed"] = s["exit"] == "0" and s["years"] == 65
        s["expected"] = s["completed"] and s["y0_matches_param"] and not s["release_spike"] and not s["stranded"]
    except Exception as e:
        s["error"] = repr(e)[:200]; s["completed"] = False; s["expected"] = False
        s["log_tail"] = [l for l in log.strip().splitlines() if "FATAL" in l or "EXCEPTION" in l or "failed" in l][-2:]
    S[nm] = s
# retries of runs whose end-of-run NetCDF write failed (transient HDF error): score the retry under the original name, keep the note
for d in sorted(R.glob("*_R2_LF")):
    base = d.name.replace("_R2", ""); first = S[base]
    import shutil
    S[base] = None; s = {"cmt": first["cmt"], "tmpl": first["tmpl"], "params": first["params"], "lf": True, "dedup_test": False, "param_cn": first["param_cn"]}
    s.update(score(d.name)); log = (d / "run.log").read_text(); s["exit"] = re.findall(r"EXIT_CODE=(\d+)", log)[-1]
    av = np.array(s["_series"]["AVLN"]); s["AVLN_max"] = float(np.nanmax(av)); s["AVLN_max_year"] = int(np.nanargmax(av))
    dj = np.diff(av); s["AVLN_max_jump"] = float(np.nanmax(dj)); s["AVLN_max_jump_year"] = int(np.nanargmax(dj) + 1)
    so = v(d.name, "SOC")[-1]; on = v(d.name, "ORGN")[-1]; ok = (on > 0) & np.isfinite(so)
    cnl = np.where(ok, so / np.where(on > 0, on, 1), np.inf); s["stranded_ORGN_lowCN"] = float(np.nansum(on[ok & (cnl < 5)]))
    s["y0_matches_param"] = bool(abs(s["y0_cn_min"] - s["param_cn"]) < 0.005 * s["param_cn"] and abs(s["y0_cn_max"] - s["param_cn"]) < 0.005 * s["param_cn"])
    s["release_spike"] = s["AVLN_max_jump"] > JUMP; s["stranded"] = s["stranded_ORGN_lowCN"] > STRAND
    s["completed"] = s["exit"] == "0" and s["years"] == 65
    s["expected"] = s["completed"] and s["y0_matches_param"] and not s["release_spike"] and not s["stranded"]
    s["note"] = f"retry {d.name}: first attempt {base} hit a NetCDF HDF write error at the end of eq (exit {first['exit']})"
    S[base] = s
for k, s in S.items():
    n = [s["note"]] if s.get("note") else []
    if s.get("dedup_test"): n.append("dedupTEST param copy")
    if s.get("completed") and s["NPP_last10"] < 10: n.append("veg collapse (NPP<10)")
    s["note"] = "; ".join(n)
json.dump(S, open(OUT / "data/allcmt_scores.json", "w"), indent=1, default=float)
g = lambda x, f="%.3g": "-" if x is None else (f % x if isinstance(x, (float, int)) and not isinstance(x, bool) else str(x))
H = "| run | CMT | tmpl | params | layer fix | exit | param C:N | year-0 C:N | AVLN end total | AVLN end unrooted | max 1-yr AVLN rise (eq yr) | ORGN in layers C:N<5 | release spike | stranded N | humic C:N | 1st mineral C:N | NPP last10 | expected | note |"
L = [H, "|" + "---|" * H.count("|")][:2]; L[1] = "|" + "---|" * (H.count("|") - 1)
for nm, s in S.items():
    pp = s["params"] + ("+dedupTEST" if s["dedup_test"] else "")
    if "error" in s:
        L.append(f"| {nm} | {s['cmt']:02d} | {s['tmpl']} | {pp} | {int(s['lf'])} | {s['exit']} | {s['param_cn']:.2f} | not run: {'; '.join(s['log_tail'])[:110]} |" + " - |" * 9 + " **no** | not runnable |"); continue
    a = s["AVLN_split_last"]; h = s["CN_last_year"]
    L.append(f"| {nm} | {s['cmt']:02d} | {s['tmpl']} | {pp} | {int(s['lf'])} | {s['exit']} | {s['param_cn']:.2f} | {s['y0_cn_min']:.2f}{'' if s['y0_matches_param'] else ' MISMATCH'} | {g(a['total'])} | {g(a['unrooted'])} | {g(s['AVLN_max_jump'])} ({s['AVLN_max_jump_year']}) | {g(s['stranded_ORGN_lowCN'], '%.0f')} | {'**YES**' if s['release_spike'] else 'no'} | {'**YES**' if s['stranded'] else 'no'} | {g(h['humic'])} | {g(h['first_mineral'])} | {g(s['NPP_last10'])} | {'yes' if s['expected'] else '**no**'} | {s['note']} |")
(OUT / "data/allcmt_table.md").write_text("\n".join(L) + "\n")
for lab, f in (("NOTCOMPLETED", lambda s: not s["completed"]), ("SPIKE", lambda s: s.get("release_spike")), ("STRANDED", lambda s: s.get("stranded")),
               ("Y0MISMATCH", lambda s: s.get("y0_matches_param") is False), ("EXPECTED", lambda s: s["expected"])):
    print(lab, len([k for k, s in S.items() if f(s)]), " ".join(k for k, s in S.items() if f(s)))
# ---------- figures ----------
cm = sorted(pcheck); x = np.arange(len(cm))
fig, ax = plt.subplots(figsize=(14, 4.5))
ax.bar(x - 0.27, [pcheck[c]["repo"] for c in cm], 0.27, color="#bbb", label="repo file (unchanged)")
ax.bar(x, [pcheck[c]["A"] for c in cm], 0.27, color="#1a7", label="reading A copy")
ax.bar(x + 0.27, [pcheck[c]["pre"] or 0 for c in cm], 0.27, color="#47c", label="pre-99cb5928 (0 = CMT added later)")
y0 = {c: S[f"T{c:02d}A"]["y0_cn_min"] for c in cm if f"T{c:02d}A" in S and "y0_cn_min" in S[f"T{c:02d}A"]}
for c, val in y0.items(): ax.plot(cm.index(c), val, "k_", ms=12, mew=2)
ax.plot([], [], "k_", ms=12, mew=2, label="model year-0 C:N (Toolik-template run)")
ax.set_xticks(x); ax.set_xticklabels([f"{c:02d}" for c in cm], fontsize=8); ax.set_ylabel("uniform start C:N"); ax.axhline(40, ls=":", c="r", lw=0.8)
ax.legend(fontsize=8, ncol=2); ax.set_title("ALLCMT fig 1: start C:N per CMT (only 06/31/55/61 change); black tick = model year-0 value")
fig.tight_layout(); fig.savefig(OUT / "figures/allcmt_fig1_start_cn.png", dpi=105)
runs = sorted({k.replace("_LF", "") for k, s in S.items() if s["completed"]})
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
for i, lf in enumerate((False, True)):
    for k in runs:
        kk = k + ("_LF" if lf else "")
        if kk not in S or not S[kk]["completed"]: continue
        s = S[kk]; col = "#d33" if s["cmt"] in CHG and s["params"] == "A" else ("#999" if s["params"] == "U" else "#7ab")
        lw = 2 if s["cmt"] in CHG else 0.8
        ax[i].plot(np.maximum(s["_series"]["AVLN"], 1e-3), color=col, lw=lw, ls="-" if s["tmpl"] == "T" else "--")
    ax[i].set_yscale("log"); ax[i].set_xlabel("eq year (after pr10)"); ax[i].set_title(("layer_n_remap_fix 1 + layer_bookkeep_fix 1" if lf else "defaults (legacy layer N remap)"))
ax[0].set_ylabel("column AVLN (g N m-2)")
for c, l in (("#d33", "changed CMT, reading A"), ("#999", "changed CMT, unscaled"), ("#7ab", "unchanged CMT")): ax[1].plot([], [], color=c, label=l)
ax[1].plot([], [], "k-", label="Toolik template"); ax[1].plot([], [], "k--", label="bog template"); ax[1].legend(fontsize=8)
fig.suptitle("ALLCMT fig 2: column AVLN, all completed runs, fresh pr10+eq65 (NOT equilibrium)"); fig.tight_layout(); fig.savefig(OUT / "figures/allcmt_fig2_avln.png", dpi=105)
fig, ax = plt.subplots(figsize=(14, 4.5)); lab = [k for k in runs]; xx = np.arange(len(lab))
ax.bar(xx - 0.2, [S[k]["stranded_ORGN_lowCN"] + 0.1 for k in lab], 0.4, color="#c84", label="defaults")
ax.bar(xx + 0.2, [(S[k + "_LF"]["stranded_ORGN_lowCN"] if k + "_LF" in S and S[k + "_LF"]["completed"] else 0) + 0.1 for k in lab], 0.4, color="#1a7", label="layer fixes 1+1")
ax.set_yscale("log"); ax.set_xticks(xx); ax.set_xticklabels(lab, rotation=90, fontsize=7); ax.axhline(STRAND, ls=":", c="r"); ax.set_ylabel("ORGN in layers with C:N<5, last yr (g N m-2)")
ax.legend(fontsize=8); ax.set_title("ALLCMT fig 3: stranded deep N (organic N left on near-zero C), defaults vs layer fixes"); fig.tight_layout()
fig.savefig(OUT / "figures/allcmt_fig3_stranded_n.png", dpi=105)
