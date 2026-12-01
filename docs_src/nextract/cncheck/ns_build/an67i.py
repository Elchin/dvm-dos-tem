import numpy as np, os
T = os.path.expanduser("~/tem-dev/hg_t2/"); Z = np.load(T + "dataN2/an67b_series.npz")
for lab, a, b in (("y120-200 (B5-B8 all 14-layer, B5 flicker at 207)", 120, 200), ("y800-860 (B5-B7 15-layer; B8 14-layer)", 800, 860)):
    print("==", lab)
    for k in ["B1", "B2", "B4", "B5", "B6", "B7", "B8"]:
        f = lambda v: float(np.nanmean(Z[f"{k}_{v}"][a:b])); up = Z[f"{k}_UP"][a:b][:, :4].sum(1).mean(); og = Z[f"{k}_UPORG"][a:b][:, :4].sum(1).mean()
        print(f"  {k}: GPP {f('GPP'):6.1f} NPP {f('NPP'):6.1f} LAI {f('LAI'):.2f} vasc uptake {up:.3f} (org {og:.3f}) AVLN {f('AVLN'):.2f} NETNMIN {f('NETNMIN'):.3f} NIMMOB {f('NIMMOB'):.3f} RHSOM {f('RHSOM'):6.1f}")
