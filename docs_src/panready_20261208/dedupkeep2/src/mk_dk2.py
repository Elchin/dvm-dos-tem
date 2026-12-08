#!/usr/bin/env python3
"""Stage fresh pr10+eq65 runs for CMT75/92/93 on the dedupKEEP2 parameter copy (second = production-matching blocks kept).
Same templates/settings as the all-CMT test (Toolik NL_P01_S and bog W5b, --force-cmt), default and layer_n_remap_fix/layer_bookkeep_fix 1."""
import sys
from pathlib import Path
sys.argv = [sys.argv[0], "item1"]
exec((Path.home() / "tem-dev/panarctic_ready/mk_sites.py").read_text().split("what = sys.argv[1]")[0])
PK = P / "params_readingA_dedupKEEP2/parameters"; LFX = {"layer_n_remap_fix": 1, "layer_bookkeep_fix": 1}
for c in (75, 92, 93):
    for t, cfg in (("T", TLK), ("W", BOG)):
        for lf in (False, True):
            nm = f"{t}{c}K" + ("_LF" if lf else ""); d = site(f"DK2/{nm}", cfg, PK, LFX if lf else None)
            print(f"DK2_{nm} {B1} {d} -p 10 -e 65 --force-cmt {c}")
