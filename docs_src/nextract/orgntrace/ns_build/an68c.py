import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/")
def g(v):
    d = Dataset(T + f"sites2/N2_T_GRID_B6/output/{v}_yearly_eq.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
A = g("AVLN"); O = g("ORGN"); N = g("NETNMIN"); C = sum(g(v) for v in ("SOMRAWC","SOMA","SOMPR","SOMCR"))
out = {}
for y in range(570, 600):
    nl = int((O[y] > 0.01).sum())
    out[y] = dict(nl=nl, avln=[float(x) for x in A[y, :16]], netnmin=[float(x) for x in N[y, :16]], total=float(np.nansum(A[y])))
# stranded layer physical identity: ORGN and C of the layer holding the pool, before (idx 9) and after (idx 10)
print("y585 idx9 ORGN %.2f C %.0f C:N %.1f ; y586 idx10 ORGN %.2f C %.0f C:N %.1f" % (O[585,9], C[585,9], C[585,9]/O[585,9], O[586,10], C[586,10], C[586,10]/O[586,10]))
print("y585 idx10 ORGN %.2f C %.0f ; y586 idx9 ORGN %.2f C %.0f" % (O[585,10], C[585,10], O[586,9], C[586,9]))
json.dump(out, open(T + "dataN2/an68c.json", "w"))
