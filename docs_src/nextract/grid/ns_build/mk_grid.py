#!/usr/bin/env python3
"""Section 65 GRID arm edits on a site's PARAMETER COPY (repo parameters/ untouched): usage mk_grid.py SITE_NAME ARM (B1..B8).
Every arm: config.js model_settings.bnf_asym 0.15, cmt_bgcsoil.txt CMT06 fnloss 0.0041.  Moss ON arms (B5-B8): CMT06 initcnevenl and cnevenbl for Lichens/Feather divided by the
section 64 per-PFT factors (m_lichen, m_feather), cmt_calparbgc.txt CMT06 nmax for Sphagnum x0.244.  NORG a_p scale L (B1/B5 1.0, B2/B6 0.6, B3/B7 0.35, B4/B8 0.20) is done by mkpar.py (not here)."""
import json, re, sys
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; ARMS = {"B1": (0, 1.0), "B2": (0, 0.6), "B3": (0, 0.35), "B4": (0, 0.2), "B5": (1, 1.0), "B6": (1, 0.6), "B7": (1, 0.35), "B8": (1, 0.2)}
MM = json.loads((Path.home() / "tem-dev/hg_t2/dataN2/an64.json").read_text())["moss_m_for_target"]   # lichen, feather, Sphagnum (uptake factor to hit the s64 targets)
M_LICH, M_FEATH, NMAX_SPH = MM[0], MM[1], 0.244
def edit_row(f, label, changes):
    """CMT06 block only; changes {col_index: fn(old_float)->new_float}; whitespace layout kept; exactly one match required."""
    L = f.read_text().splitlines(keepends=True); inb = False; hit = []
    for i, l in enumerate(L):
        if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(r"^//\s*CMT06\b", l))
        if inb and re.search(r"//\s*" + label + r"\b", l):
            v, c = l.split("//", 1); toks = list(re.finditer(r"\S+", v)); new = v; rec = []
            for ci in sorted(changes, reverse=True):
                m = toks[ci]; old = float(m.group()); nv = changes[ci](old); s = f"{nv:.10g}"; new = new[:m.start()] + s + new[m.end():]; rec.append((ci, old, nv))
            L[i] = new + "//" + c; hit.append((i + 1, sorted(rec)))
    assert len(hit) == 1, (label, hit); f.write_text("".join(L)); return hit[0]
site, arm = sys.argv[1], sys.argv[2]; moss, Ls = ARMS[arm]; d = S2 / f"N2_T_{site}"; rec = {"arm": arm, "moss_on": moss, "norg_scale": Ls}
cfgf = d / "config.js"; cfg = json.loads(cfgf.read_text()); ms = cfg["model_settings"]; rec["bnf_asym_old"] = ms.get("bnf_asym"); ms["bnf_asym"] = 0.15; cfgf.write_text(json.dumps(cfg, indent=2) + "\n")
assert ms["bnf_scheme"] == 3 and ms["bnf_const"] == 0.0 and ms["layer_n_remap_fix"] == 1 and ms["n_org_uptake"] == 1, ms
rec["fnloss"] = edit_row(d / "params/cmt_bgcsoil.txt", "fnloss", {0: lambda o: 0.0041}); assert abs(rec["fnloss"][1][0][1] - 0.01) < 1e-12
if moss:
    for lab in ("initcnevenl", "cnevenbl"):
        rec[lab] = edit_row(d / "params/cmt_bgcvegetation.txt", lab, {4: lambda o: o / M_LICH, 5: lambda o: o / M_FEATH})
    rec["nmax"] = edit_row(d / "params/cmt_calparbgc.txt", "nmax", {6: lambda o: o * NMAX_SPH})
(d / "grid_record.json").write_text(json.dumps(rec) + "\n"); print(site, json.dumps(rec))
