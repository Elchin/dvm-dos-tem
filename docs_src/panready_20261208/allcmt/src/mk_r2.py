#!/usr/bin/env python3
"""Retry the 3 layer-fix runs whose end-of-run NetCDF write failed (HDF error after 65 eq yr). Fresh dirs *_R2_LF; first attempts kept as-is."""
import sys
from pathlib import Path
sys.argv = [sys.argv[0], "item1"]
exec((Path.home() / "tem-dev/panarctic_ready/mk_sites.py").read_text().split("what = sys.argv[1]")[0])
LFX = {"layer_n_remap_fix": 1, "layer_bookkeep_fix": 1}
for nm, cfg, c in (("T32A", TLK, 32), ("W31A", BOG, 31), ("W32A", BOG, 32)):
    d = site(f"AC/{nm}_R2_LF", cfg, PA, LFX); print(f"AC_{nm}_R2_LF {B1} {d} -p 10 -e 65 --force-cmt {c}")
