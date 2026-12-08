#!/usr/bin/env python3
"""One line per CMT from allcmt_scores.json -> allcmt_summary.md (default vs layer fixes, per template)."""
import json, sys
from pathlib import Path
O = Path(sys.argv[1]); S = json.load(open(O / "data/allcmt_scores.json")); C = {}
for k, s in S.items(): C.setdefault(s["cmt"], []).append((k, s))
CHG = {6, 31, 55, 61}
f = lambda s: ("crash/not run" if not s.get("completed") else
               ("SPIKE+stranded %.0f" % s["stranded_ORGN_lowCN"] if s["release_spike"] and s["stranded"] else
                "SPIKE" if s["release_spike"] else "stranded %.0f" % s["stranded_ORGN_lowCN"] if s["stranded"] else "ok"))
L = ["| CMT | changed | template | year-0 C:N (A) = param | default A | default U | layer fixes A | layer fixes U | AVLN end A default / fixes | NPP last10 A default | note |", "|" + "---|" * 11]
for c in sorted(C):
    for t in ("T", "W"):
        g = {k: s for k, s in C[c] if s["tmpl"] == t}
        if not g: continue
        dd = any(s.get("dedup_test") for s in g.values()); sfx = "_DD" if dd else ""
        a, u = g.get(f"{t}{c:02d}A{sfx}"), g.get(f"{t}{c:02d}U")
        al, ul = g.get(f"{t}{c:02d}A{sfx}_LF"), g.get(f"{t}{c:02d}U_LF")
        y0 = "-" if not a or "y0_cn_min" not in a else ("%.2f %s" % (a["y0_cn_min"], "yes" if a["y0_matches_param"] else "NO"))
        av = "-" if not a or not a.get("completed") else "%.3g / %s" % (a["AVLN_split_last"]["total"], "%.3g" % al["AVLN_split_last"]["total"] if al and al.get("completed") else "-")
        notes = []
        if dd: notes.append("repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy")
        if c == 0: notes.append("bare ground: 'Problem with initial parameter files', not a vegetated cohort")
        if t == "W" or c != 6 and t == "T": notes.append("forced-CMT test" if not (c == 6 and t == "T") else "")
        if c == 6 and t == "T": notes.append("native Toolik site")
        if any(s.get("note", "").startswith("retry") for s in g.values()): notes.append("LF run retried after transient NetCDF write error")
        if a and a.get("completed") and a["NPP_last10"] < 10: notes.append("veg collapse in this template")
        L.append(f"| {c:02d} | {'**yes**' if c in CHG else 'no'} | {'Toolik' if t == 'T' else 'bog W5b'} | {y0} | {f(a) if a else '-'} | {f(u) if u else '-'} | {f(al) if al else '-'} | {f(ul) if ul else '-'} | {av} | {'%.3g' % a['NPP_last10'] if a and a.get('completed') else '-'} | {'; '.join(n for n in notes if n)} |")
(O / "data/allcmt_summary.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
