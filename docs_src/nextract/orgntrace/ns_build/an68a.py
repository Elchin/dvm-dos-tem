import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/")
def g(site, v, stage):
    d = Dataset(T + f"sites2/{site}/output/{v}_yearly_{stage}.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
arms = [("F1","N2_T_RBLD_F1","N2_T_RBLD_S1"),("F0","N2_T_RBLD_F0","N2_T_RBLD_S0"),("B1","N2_T_GRID_B1","N2_T_GRID_B1S"),("B2","N2_T_GRID_B2","N2_T_GRID_B2S"),
        ("B4","N2_T_GRID_B4","N2_T_GRID_B4S"),("B5","N2_T_GRID_B5","N2_T_GRID_B5S"),("B6","N2_T_GRID_B6","N2_T_GRID_B6S"),("B7","N2_T_GRID_B7","N2_T_GRID_B7S"),("B8","N2_T_GRID_B8","N2_T_GRID_B8S")]
def split(A, O, y0, y1):
    """A, O: (yr, layer). rooted soil layers = 1..7 (14 ORGN layers) or 1..8 (15), from the root profile (0.5 m, ROOTTHICK 0.1) and the restart layer tops."""
    out = []
    for y in range(y0, y1):
        nl = int((O[y] > 0.01).sum())
        top = 8 if nl >= 15 else 7
        a = np.nan_to_num(A[y]); tot = a.sum(); l0 = a[0]; rooted = a[1:top + 1].sum(); unr = a[top + 1:].sum()
        out.append((tot, l0, rooted, unr, nl))
    return np.array(out)
R = {}
for k, eqs, sps in arms:
    R[k] = {}
    for stage, site, win in (("eq", eqs, (950, 1000)), ("sp", sps, (150, 200))):
        try:
            A = g(site, "AVLN", stage); O = g(site, "ORGN", stage)
        except Exception as e:
            print(k, stage, "ERR", e); continue
        y1 = min(win[1], A.shape[0]); s = split(A, O, win[0], y1).mean(0)
        R[k][stage] = dict(win=[win[0], y1], total=s[0], L0=s[1], rooted_soil=s[2], unrooted_soil=s[3], nl=s[4])
        print(f"{k:3s} {stage} y{win[0]}-{y1-1}: total {s[0]:.3f} | moss L0 {s[1]:.3f} | rooted soil {s[2]:.3f} | unrooted soil {s[3]:.3f} | nl {s[4]:.1f} | total-L0 {s[0]-s[1]:.3f} | rooted+L0 {s[1]+s[2]:.3f}")
# B6 eq pre-switch window (14-layer) and B5-B8 dead-layer-era windows
for k, site, w in (("B5","N2_T_GRID_B5",(231,266)),("B6","N2_T_GRID_B6",(546,581)),("B7","N2_T_GRID_B7",(680,713)),("B8","N2_T_GRID_B8",(820,860))):
    A = g(site, "AVLN", "eq"); O = g(site, "ORGN", "eq"); s = split(A, O, w[0], w[1]).mean(0)
    R[k]["eq_14layer"] = dict(win=list(w), total=s[0], L0=s[1], rooted_soil=s[2], unrooted_soil=s[3], nl=s[4])
    print(f"{k:3s} eq14 y{w[0]}-{w[1]-1}: total {s[0]:.3f} | moss L0 {s[1]:.3f} | rooted soil {s[2]:.3f} | unrooted soil {s[3]:.3f} | nl {s[4]:.1f}")
json.dump(R, open(T + "dataN2/an68a.json", "w"), default=float, indent=1)
