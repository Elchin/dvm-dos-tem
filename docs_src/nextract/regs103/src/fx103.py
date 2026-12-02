"""§103 figure extractor (read-only): yearly NPP, org/active-mineral AVLN and per-layer C:N (layers 4-8) for REF, §102 A246, §103 A246L46.
usage: fx103.py OUT.json"""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"
def lay(s, v):
    x = np.ma.filled(nc.Dataset(S / s / "output" / f"{v}_yearly_eq.nc")[v][:, :, 0, 0].astype(float), np.nan); x[np.abs(x) > 1e20] = np.nan; return x
ys = lambda s, v: np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), float))
R = {}
for k, s in (("REF", "N2_T_R101_W_REF"), ("A246", "N2_T_R102_V_A246"), ("A246L46", "N2_T_R103_V_A246L46")):
    dz, ty, av, on = lay(s, "LAYERDZ"), lay(s, "LAYERTYPE"), lay(s, "AVLN"), lay(s, "ORGN")
    C = sum(np.nan_to_num(lay(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    top = np.nancumsum(np.nan_to_num(dz), 1) - np.nan_to_num(dz)
    org = np.nansum(np.where(ty < 3, av, 0), 1); actm = np.nansum(np.where((ty == 3) & (top < 0.75), av, 0), 1)
    R[k] = dict(site=s, NPP=ys(s, "NPP").tolist(), AVLN_org=org.tolist(), AVLN_actmin=actm.tolist(),
                CN={str(i): (C[:, i] / on[:, i]).tolist() for i in range(4, 9)})
json.dump(R, open(sys.argv[1], "w"))
