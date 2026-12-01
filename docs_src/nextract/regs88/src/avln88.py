#!/usr/bin/env python3
"""§88: AVLN at matched depth (L1-5 = il<5) in g N m-2 and ug N per g soil, with the model's CMT06 bulk densities (cmt_envground.txt); also layers 1-4 (no moss layer). usage: avln88.py OUT.json Y0 Y1 SITE..."""
import re, sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; out, y0, y1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); R = {}
L = (S / "N2_T_R86_M_A/params/cmt_envground.txt").read_text().splitlines(); cur = None; bd = {}
for l in L:
    m = re.match(r"//\s*CMT(\d+)", l)
    if m: cur = int(m.group(1))
    if cur == 6 and "bulkden" in l: bd[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h", 3: "h"}
for s in sys.argv[4:]:
    d = S / s / "output"
    def rd(v):
        a = nc.Dataset(d / f"{v}_yearly_eq.nc")[v][:]; return (np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else a.astype(float))[y0 - 1:y1, :, 0, 0]
    A, Z, T = rd("AVLN"), rd("LAYERDZ"), rd("LAYERTYPE"); a = np.nanmean(A, axis=0); z = np.nanmean(Z, axis=0); t = np.round(np.nanmean(T, axis=0)).astype(int)
    mass = np.array([z[i] * bd[tm[t[i]]] for i in range(5)]); av = a[:5]
    R[s] = {"years": [y0, y1], "AVLN_L1_5": float(av.sum()), "AVLN_L2_5": float(av[1:].sum()), "AVLN_moss_layer": float(av[0]), "AVLN_column": float(np.nansum(a)), "dz_L1_5": float(z[:5].sum()), "soil_mass_L1_5_g_m2": float(mass.sum()),
            "ugN_g_L1_5": float(av.sum() / mass.sum() * 1e6), "ugN_g_L2_5": float(av[1:].sum() / mass[1:].sum() * 1e6), "ugN_g_moss_layer": float(av[0] / mass[0] * 1e6), "layer_AVLN": [float(x) for x in av]}
    print(s, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in R[s].items() if k != "layer_AVLN"})
json.dump(R, open(out, "w"), indent=1)
