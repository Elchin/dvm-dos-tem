#!/usr/bin/env python3
"""All-CMT reading-A test: stage fresh pr10+eq65 runs (75 yr, NOT equilibrium). Every CMT forced onto the Toolik CMT06 template
(upland, deep_carbon 1, thermal_solver 1); the 8 wetland-list CMTs also forced onto the bog W5b template (wetland on, deep_carbon 0).
Changed CMTs (06/31/55/61) also run with the UNSCALED copy. usage: mk_allcmt.py base | lf CMT... ; prints jobs."""
import sys, re
from pathlib import Path
sys.argv, ARGS = [sys.argv[0], "item1"], sys.argv[1:]
src = (Path.home() / "tem-dev/panarctic_ready/mk_sites.py").read_text().split("what = sys.argv[1]")[0]
exec(src)  # defines site(), spec(), TLK, BOG, PU, PA, B1, R
R2 = R / "AC"; R2.mkdir(exist_ok=True)
import builtins
def site2(name, cfg, pp, ms=None):  # same as site() but under runs/AC
    global R
    return site("AC/" + name, cfg, pp, ms)
CMTS = [int(m) for m in re.findall(r"^// *CMT(\d\d)", (PA / "cmt_bgcsoil.txt").read_text(), re.M)]
WET = [6, 31, 32, 55, 61, 75, 92, 93]; CHG = [6, 31, 55, 61]
LFX = {"layer_n_remap_fix": 1, "layer_bookkeep_fix": 1}
mode = ARGS[0]
PD = P / "params_merged_85ebb030_readingA_dedupTEST/parameters"  # TEST copy: later duplicate CMT75/92/93 blocks dropped (calparbgc, bgcvegetation)
for c in (CMTS if mode == "base" else [int(x) for x in ARGS[1:]]):
    for tmpl, cfg, wet_only in (("T", TLK, False), ("W", BOG, True)):
        if wet_only and c not in WET: continue
        for tag, pp in (((("A", PD),) if mode.startswith("dd") else (("A", PA), ("U", PU)))):
            if tag == "U" and c not in CHG: continue
            nm = f"{tmpl}{c:02d}{tag}" + ("_DD" if mode.startswith("dd") else "") + ("_LF" if mode.endswith("lf") else "")
            d = site2(nm, cfg, pp, LFX if mode.endswith("lf") else None)
            print(f"AC_{nm} {B1} {d} -p 10 -e 65 --force-cmt {c}")
